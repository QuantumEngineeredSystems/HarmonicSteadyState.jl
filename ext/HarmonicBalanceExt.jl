module HarmonicBalanceExt

using DocStringExtensions: TYPEDSIGNATURES
using Symbolics: Symbolics, get_variables, Num
using HarmonicBalance: HarmonicBalance, get_Jacobian
using QuestBase:
    QuestBase,
    DifferentialEquation,
    declare_variable,
    get_independent_variables,
    substitute_all,
    d,
    var_name
using HarmonicSteadyState: HarmonicSteadyState
using HarmonicSteadyState: LinearResponse
using HarmonicSteadyState.LinearResponse: ResponseMatrix
using ProgressMeter: ProgressMeter, Progress, next!

"""
$(TYPEDSIGNATURES)

Obtain the symbolic linear response matrix of a `diff_eq` corresponding to a perturbation frequency `freq`.
This routine cannot accept a `HarmonicEquation` since there, some time-derivatives are already dropped.
`order` denotes the highest differential order to be considered.

"""
function get_response_matrix(diff_eq::DifferentialEquation, freq::Num; order=2)::Matrix
    Symbolics.@variables T
    time = get_independent_variables(diff_eq)[1]

    eom = HarmonicBalance.harmonic_ansatz(diff_eq, time)

    # replace the time-dependence of harmonic variables by slow time BUT do not drop any derivatives
    eom = HarmonicBalance.slow_flow(eom; fast_time=time, slow_time=T, degree=order + 1)

    eom = HarmonicBalance.fourier_transform(eom, time)

    # get the response matrix by summing the orders
    # M = Symbolics.jacobian(eom.equations, get_variables(eom))
    M = get_Jacobian(eom.equations, get_variables(eom))
    for n in 1:order
        # M += (im * freq)^n * Symbolics.jacobian(eom.equations, d(get_variables(eom), T, n))
        M += (im * freq)^n * get_Jacobian(eom.equations, d(get_variables(eom), T, n))
    end
    M = substitute_all(
        M, [var => declare_variable(var_name(var)) for var in get_variables(eom)]
    )
    return M
end

function _get_response_matrix_blocks(diff_eq::DifferentialEquation; order=2)
    Symbolics.@variables T
    time = get_independent_variables(diff_eq)[1]

    eom = HarmonicBalance.harmonic_ansatz(diff_eq, time)
    eom = HarmonicBalance.slow_flow(eom; fast_time=time, slow_time=T, degree=order + 1)
    eom = HarmonicBalance.fourier_transform(eom, time)

    vars = HarmonicBalance.get_variables(eom)
    var_subs = Dict(var => declare_variable(var_name(var)) for var in vars)
    blocks = Matrix{Num}[]
    push!(blocks, substitute_all(get_Jacobian(eom.equations, vars), var_subs))
    for n in 1:order
        push!(blocks, substitute_all(get_Jacobian(eom.equations, d(vars, T, n)), var_subs))
    end
    return blocks, eom.variables
end

"Get the response matrix corresponding to `res`.
Any substitution rules not specified in `res` can be supplied in `rules`."
function HarmonicSteadyState.LinearResponse.ResponseMatrix(
    res::HarmonicSteadyState.Result; rules=Dict()
)
    what = "compute the response matrix"
    eom = HarmonicSteadyState._harmonic_equation(res, what)
    natural_equation = HarmonicSteadyState._natural_equation(eom, what)

    raw_blocks, hvars = _get_response_matrix_blocks(natural_equation)
    sub_rules = merge(res.fixed_parameters, rules)
    symbols = HarmonicSteadyState._free_symbols(res)
    n = length(hvars)

    compiled_blocks = HarmonicSteadyState.LinearResponse._RealMatFn![]
    for blk in raw_blocks
        blk_sub = QuestBase.substitute_all.(blk, Ref(sub_rules))
        _, f! = Symbolics.build_function(blk_sub, symbols; expression=Val(false), cse=true)
        push!(
            compiled_blocks,
            HarmonicSteadyState.LinearResponse._RealMatFn!(
                (out, vals) -> (f!(out, vals); nothing)
            ),
        )
    end

    # Lightweight elementwise accessors backed by the compiled blocks (no extra build_function calls)
    compiled_M = Matrix{Function}(undef, n, n)
    for idx in CartesianIndices((n, n))
        i, j = idx[1], idx[2]
        compiled_M[i, j] = function (args)
            vals = Float64[Float64(real(args[k])) for k in 1:length(symbols)]
            Δ = args[end]
            buf = Matrix{Float64}(undef, n, n)
            acc = zero(ComplexF64)
            pow = one(ComplexF64)
            factor = im * ComplexF64(Δ)
            for blk! in compiled_blocks
                blk!(buf, vals)
                acc += pow * buf[i, j]
                pow *= factor
            end
            return acc
        end
    end
    return ResponseMatrix(compiled_M, symbols, hvars, compiled_blocks)
end

"""
$(TYPEDSIGNATURES)

Calculate the linear response of the system for a given branch.
Evaluates the linear response by solving the linear response ODE for each stable solution
and input frequency in the given range.

# Arguments
- `res`: Result object containing the system's solutions
- `nat_var::Num`: Natural variable to evaluate in the response
- `Ω_range`: Range of frequencies to evaluate
- `branch::Int`: Branch number to analyze
- `show_progress=true`: Whether to show a progress bar

# Returns
- Array{P,2}: Response matrix where rows correspond to frequencies and columns to stable solutions
"""
function HarmonicSteadyState.get_linear_response(
    res::HarmonicSteadyState.Result{D,S,P},
    nat_var::Num,
    Ω_range,
    branch::Int;
    show_progress=true,
) where {D,S,P}
    stable = HarmonicSteadyState.get_class(res, branch, "stable") # boolean array
    !any(stable) && error("Cannot generate a spectrum - no stable solutions!")

    response = ResponseMatrix(res) # the compiled response matrix blocks
    stable_indices = findall(stable)
    C = Array{P,2}(undef, length(Ω_range), length(stable_indices))

    bar = if show_progress
        Progress(
            length(C);
            dt=1,
            desc="Solving the linear response ODE for each solution and input frequency ... ",
            barlen=50,
        )
    else
        nothing
    end

    n = length(response.variables)
    uv_pairs = LinearResponse._get_uv_pairs(response.variables)
    a_indices = LinearResponse._get_as(response.variables)
    force_pert = ComplexF64[isodd(k) ? 1.0 + 0.0im : 0.0 + 1.0im for k in 1:n]
    M_buf = Matrix{ComplexF64}(undef, n, n)
    rhs1 = Vector{ComplexF64}(undef, n)
    rhs2 = Vector{ComplexF64}(undef, n)

    for (column, index) in enumerate(stable_indices)
        s = HarmonicSteadyState.get_single_solution(res; branch=branch, index=index)
        vals = Float64[Float64(real(s[var])) for var in response.symbols]
        mats = LinearResponse._assemble_response_blocks(response, vals)
        ω_pairs = Float64[
            Float64(
                real(
                    Symbolics.SymbolicUtils.unwrap_const(
                        Symbolics.unwrap(substitute_all(response.variables[p[1]].ω, s))
                    ),
                ),
            ) for p in uv_pairs
        ]
        for (row, Ω) in enumerate(Ω_range)
            C[row, column] = LinearResponse._get_response_from_blocks(
                mats, uv_pairs, ω_pairs, a_indices, force_pert, M_buf, rhs1, rhs2, Ω
            )
            isnothing(bar) || next!(bar)
        end
    end
    return C
end

end # module
