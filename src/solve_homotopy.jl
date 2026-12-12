"""
    get_steady_states(
        prob::HomotopyContinuationProblem,
        method::HomotopyContinuationMethod;
        show_progress=true,
        sorting=:nearest,
        classify_default=true,
        verbose=false
        )

Solves `problem` with the `method` over the ranges specified by `swept_parameters`,
keeping `fixed_parameters` constant.
`swept_parameters` accepts pairs mapping symbolic variables to arrays or ranges.
`fixed_parameters` accepts pairs mapping symbolic variables to numbers.

### Keyword arguments
- `show_progress`: Indicate whether a progress bar should be displayed.
- `sorting`: the method used by `sort_solutions` to get continuous solutions branches.
    The current options are `:hilbert` (1D sorting along a Hilbert curve), `:nearest`
    (nearest-neighbor sorting) and `:none`.
- `classify_default`: If `true`, the solutions will be classified using the default
    classification method.
- `jacobian_backend`: When constructing a problem from a `HarmonicEquation`, use an
    ADTypes backend such as `AutoForwardDiff()` to differentiate the harmonic equations.
    Load the corresponding differentiation package first. The default, `nothing`, uses
    symbolic derivatives with a numerical mass-matrix solve. For an existing problem,
    choose the backend in its `HomotopyContinuationProblem` constructor.

### Example
solving a simple harmonic oscillator
``m \\ddot{x} + γ \\dot{x} + ω_0^2 x = F \\cos(ωt)`` to obtain the response
as a function of ``ω``
```julia-repl
# having obtained a HomotopyContinuationProblem object, let's find steady states
julia> range = (ω => range(0.8, 1.2, 100) ) # 100 parameter sets to solve
julia> fixed = ParameterList(m => 1, γ => 0.01, F => 0.5, ω_0 => 1)
julia> get_steady_states(problem, range, fixed)

A steady state result for 100 parameter points

    Solution branches:   1
       of which real:    1
       of which stable:  1

    Classes: stable, physical, Hopf, binary_labels

```

It is also possible to perform 2-dimensional sweeps.
```julia-repl
# The swept parameters take precedence over fixed -> use the same fixed
julia> range = (ω => range(0.8,1.2,100), F => range(0.1,1.0,10) )

# The swept parameters take precedence over fixed -> the F in fixed is now ignored
julia> get_steady_states(problem, range, fixed)

A steady state result for 1000 parameter points

    Solution branches:   1
       of which real:    1
       of which stable:  1

    Classes: stable, physical, Hopf, binary_labels
```

"""
function get_steady_states(
    prob::HomotopyContinuationProblem,
    method::HomotopyContinuationMethod;
    show_progress=true,
    sorting=:nearest,
    classify_default=true,
    verbose=false,
)
    Random.seed!(seed(method))
    # make sure the variables are in our namespace to make them accessible later
    declare_variables(prob)

    swept_parameters = prob.swept_parameters
    fixed_parameters = prob.fixed_parameters

    unique_fixed, input_array = _prepare_input_params(
        prob, swept_parameters, fixed_parameters
    )
    verbose && @info "Find solutions"
    solutions = get_solutions(prob, method, input_array; show_progress)

    result = Result(
        solutions,
        swept_parameters,
        unique_fixed,
        prob,
        Dict(),
        zeros(Int64, size(solutions)...),
        prob.jacobian,
        seed(method),
    )

    verbose && @info "Sort solutions"
    if sorting != :none
        sort_solutions!(result; sorting, show_progress)
    end

    verbose && @info "Classify solutions"
    classify_default ? _classify_default!(result) : nothing

    return result
end

function get_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    swept,
    fixed;
    jacobian_backend=nothing,
    kwargs...,
)
    return get_steady_states(
        HomotopyContinuationProblem(
            eom, OrderedDict(swept), OrderedDict(fixed); jacobian_backend
        ),
        method;
        kwargs...,
    )
end
function get_steady_states(eom::HarmonicEquation, pairs::Union{Dict,OrderedDict}; kwargs...)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, swept, fixed; kwargs...)
end
function get_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    pairs::Union{Dict,OrderedDict};
    kwargs...,
)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, method, swept, fixed; kwargs...)
end
function get_steady_states(
    eom::HarmonicEquation, swept, fixed; jacobian_backend=nothing, kwargs...
)
    return get_steady_states(
        HomotopyContinuationProblem(
            eom, OrderedDict(swept), OrderedDict(fixed); jacobian_backend
        ),
        WarmUp();
        kwargs...,
    )
end

function get_solutions(prob, method, input_array; show_progress)
    raw = _get_raw_solution(prob, method, input_array; show_progress)

    if all(isempty.(raw))
        @warn "No solutions found!"
        return raw
    else
        pad_solutions(raw)
    end
end

"""
Reorder EACH ELEMENT of `a` to match the index permutation `order`.
If length(order) < length(array), the remaining positions are kept.
"""
function _reorder_nested(a::Array, order::Vector{Int})
    a[1] isa Union{Array,BitVector} || return a
    order =
        length(order) == length(a[1]) ? order : vcat(order, setdiff(1:length(a[1]), order)) # pad if needed
    return new_array = [el[order] for el in a]
end

"""
prepares an input vector to be parsed to the 2D phase diagram with parameters
to sweep and kwargs
"""
function _prepare_input_params(
    prob::HomotopyContinuationProblem, sweeps::OrderedDict, fixed_parameters::OrderedDict
)
    unique_fixed, permutation = unique_fixed_and_permutations(
        prob, sweeps, fixed_parameters
    )

    input_array = type_stable_parameters(sweeps, fixed_parameters)
    # order each parameter vector to match the order in prob
    input_array = getindex.(input_array, [permutation])
    # HC wants arrays, not tuples
    return unique_fixed, tuple_to_vector.(input_array)
end

"""
Random complex start parameters for the warm-up, on the scale of the targets: a standard
complex normal draw per parameter times the largest magnitude it takes in
`parameter_values`. The parameter homotopy to every target is then a relative change of
order one. Draws of order one towards targets of order ten or more make the path tracking
ill-conditioned and lose solutions.
"""
function random_start_parameters(parameter_values::AbstractArray{<:AbstractVector})
    example = first(parameter_values)
    scale = map(eachindex(example)) do i
        magnitude = maximum(p -> abs(p[i]), parameter_values)
        return iszero(magnitude) ? one(magnitude) : magnitude
    end
    return randn(complex(eltype(example)), length(example)) .* scale
end

function _solve_warmup(
    problem::HomotopyContinuationProblem,
    warm_up_method::Union{TotalDegree,Polyhedral},
    start_parameters;
    show_progress,
)
    warmup_solution = HC.solve(
        problem.system;
        start_system=method_symbol(warm_up_method),
        target_parameters=start_parameters,
        show_progress,
        alg_default_options(warm_up_method)...,
        alg_specific_options(warm_up_method)...,
    )
    return HC.solutions(warmup_solution)
end

"""
Partition `problem.system` into independent connected equation-variable blocks when
`coupling_parameters` are set to zero. Returns `(decoupled_exprs, blocks, coupling_indices)`
where each element of `blocks` is `(eq_indices, var_indices)`.
"""
function _decoupled_blocks(
    problem::HomotopyContinuationProblem, coupling_parameters::Vector{Num}
)
    coupling_indices = Int[]
    for cp in coupling_parameters
        idx = findfirst(p -> isequal(p, cp), problem.parameters)
        isnothing(idx) && throw(
            ArgumentError("Coupling parameter $cp is not among the problem parameters: \
                $(problem.parameters)."),
        )
        push!(coupling_indices, idx)
    end

    hc_params = HC.parameters(problem.system)
    hc_vars = HC.variables(problem.system)
    n = length(hc_vars)
    hc_coupling = hc_params[coupling_indices]

    decoupled_exprs = HC.ModelKit.expand.(
        HC.ModelKit.subs(
            problem.system.expressions, hc_coupling => zeros(Int, length(hc_coupling))
        ),
    )

    var_to_idx = Dict(v => i for (i, v) in enumerate(hc_vars))
    eq_vars = [
        Int[var_to_idx[v] for v in HC.ModelKit.variables(e) if haskey(var_to_idx, v)] for
        e in decoupled_exprs
    ]
    var_eqs = [Int[] for _ in 1:n]
    for i in 1:n, j in eq_vars[i]
        push!(var_eqs[j], i)
    end

    for j in 1:n
        isempty(var_eqs[j]) && throw(
            ArgumentError(
                "Variable $(problem.variables[j]) disappears from all equations when \
                setting $coupling_parameters to zero."
            ),
        )
    end

    visited_eq = falses(n)
    visited_var = falses(n)
    blocks = Tuple{Vector{Int},Vector{Int}}[]
    for start_eq in 1:n
        visited_eq[start_eq] && continue
        eq_comp = Int[]
        var_comp = Int[]
        queue_eq = Int[start_eq]
        visited_eq[start_eq] = true
        while !isempty(queue_eq)
            e = popfirst!(queue_eq)
            push!(eq_comp, e)
            for v in eq_vars[e]
                visited_var[v] && continue
                visited_var[v] = true
                push!(var_comp, v)
                for e2 in var_eqs[v]
                    visited_eq[e2] && continue
                    visited_eq[e2] = true
                    push!(queue_eq, e2)
                end
            end
        end
        sort!(eq_comp)
        sort!(var_comp)
        length(eq_comp) == length(var_comp) || throw(
            ArgumentError(
                "Decoupled block has $(length(eq_comp)) equations and $(length(var_comp)) \
                variables; cannot solve a non-square block independently.",
            ),
        )
        push!(blocks, (eq_comp, var_comp))
    end

    if length(blocks) == 1
        @warn "Setting coupling parameters $coupling_parameters to zero did not decouple \
        the system into multiple blocks."
    end

    return decoupled_exprs, blocks, coupling_indices
end

function _solve_warmup(
    problem::HomotopyContinuationProblem,
    method::DecoupledHomotopy,
    start_parameters;
    show_progress,
)
    decoupled_exprs, blocks, coupling_indices = _decoupled_blocks(
        problem, method.coupling_parameters
    )
    hc_params = HC.parameters(problem.system)
    hc_vars = HC.variables(problem.system)
    n = length(hc_vars)
    T = eltype(start_parameters)

    # Add a generic block-diagonal affine perturbation `s * (A_b * x_b + c_b)` to each
    # decoupled block so undriven blocks and isotropic points at infinity retain their full
    # generic root count when coupling is zero, then deform `(p_decoupled, s=1) ->
    # (start_parameters, s=0)`.
    s_var = HC.ModelKit.Variable(:__dh_s)
    scale = max(one(real(T)), maximum(abs, start_parameters; init=one(real(T))))
    pert_exprs = Vector{HC.ModelKit.Expression}(undef, n)

    block_sols = Vector{Vector{Vector{ComplexF64}}}(undef, length(blocks))
    for (b, (eq_idx, var_idx)) in enumerate(blocks)
        nb = length(var_idx)
        A_b = randn(T, nb, nb) .* scale
        c_b = randn(T, nb) .* scale
        b_vars = hc_vars[var_idx]
        for (local_i, global_i) in enumerate(eq_idx)
            pert_exprs[global_i] =
                sum(A_b[local_i, j] * b_vars[j] for j in 1:nb) + c_b[local_i]
        end
        b_exprs = decoupled_exprs[eq_idx] .+ pert_exprs[eq_idx]
        b_used = Set(v for e in decoupled_exprs[eq_idx] for v in HC.ModelKit.variables(e))
        b_param_idx = Int[i for (i, p) in enumerate(hc_params) if p in b_used]
        b_params = hc_params[b_param_idx]
        b_sys = HC.System(b_exprs; variables=b_vars, parameters=b_params)

        b_res = if isempty(b_param_idx)
            HC.solve(
                b_sys;
                start_system=method_symbol(method.block_method),
                show_progress=false,
                alg_default_options(method.block_method)...,
                alg_specific_options(method.block_method)...,
            )
        else
            HC.solve(
                b_sys;
                start_system=method_symbol(method.block_method),
                target_parameters=start_parameters[b_param_idx],
                show_progress=false,
                alg_default_options(method.block_method)...,
                alg_specific_options(method.block_method)...,
            )
        end
        block_sols[b] = HC.solutions(b_res)
    end

    any(isempty, block_sols) && return Vector{ComplexF64}[]

    total_sols = prod(length, block_sols)
    decoupled_sols = Vector{Vector{ComplexF64}}(undef, total_sols)
    k = 0
    for combo in Iterators.product(block_sols...)
        k += 1
        x = Vector{ComplexF64}(undef, n)
        for (b, s_b) in enumerate(combo)
            x[blocks[b][2]] .= s_b
        end
        decoupled_sols[k] = x
    end

    perturbed_sys = HC.System(
        problem.system.expressions .+ s_var .* pert_exprs;
        variables=hc_vars,
        parameters=vcat(hc_params, [s_var]),
    )

    p_decoupled = copy(start_parameters)
    p_decoupled[coupling_indices] .= zero(T)

    coupled_res = HC.solve(
        perturbed_sys,
        decoupled_sols;
        start_parameters=vcat(p_decoupled, [one(T)]),
        target_parameters=vcat(start_parameters, [zero(T)]),
        show_progress,
        alg_default_options(method)...,
    )
    return HC.solutions(coupled_res)
end

"Uses HomotopyContinuation to solve `problem` at specified `parameter_values`."
function _get_raw_solution(
    problem::HomotopyContinuationProblem,
    method::Union{WarmUp,DecoupledHomotopy},
    parameter_values;
    show_progress,
)
    warm_up_method = method isa WarmUp ? method.warm_up_method : method

    start_parameters = if isempty(method.start_parameters)
        random_start_parameters(parameter_values)
    else
        method.start_parameters
    end

    start_solutions = _solve_warmup(
        problem, warm_up_method, start_parameters; show_progress
    )

    result_full = HC.solve(
        problem.system,
        start_solutions;
        start_parameters=start_parameters,
        target_parameters=parameter_values,
        show_progress,
        alg_default_options(method)...,
    )

    raw_solutions = HC.solutions.(
        getindex.(reshape(result_full, size(parameter_values)...), 1)
    )
    # cache = HC.NewtonCache(F)
    if method.check_zero
        Threads.@threads for i in eachindex(parameter_values)
            any(is_zero.(raw_solutions[i])) && continue
            p = parameter_values[i]
            zero_root = HC.newton(problem.system, zeros(length(problem.variables)), p)
            if is_zero(zero_root.x)
                push!(raw_solutions[i], zero_root.x)
            end
        end
    end

    return raw_solutions
end

"Uses HomotopyContinuation to solve `problem` at specified `parameter_values`."
function _get_raw_solution(
    problem::HomotopyContinuationProblem,
    method::Union{TotalDegree,Polyhedral},
    parameter_values;
    show_progress,
)
    result_full = Array{Vector{Any},1}(undef, length(parameter_values))
    bar = if show_progress
        Progress(
            length(parameter_values);
            dt=1,
            desc="Solving via $(nameof(typeof(method))) homotopy ...",
            barlen=50,
        )
    else
        nothing
    end
    for i in eachindex(parameter_values) # do NOT thread this
        p = parameter_values[i]
        isnothing(bar) || ProgressMeter.next!(bar)
        result_full[i] = [
            HC.solve(
                problem.system;
                start_system=method_symbol(method),
                target_parameters=p,
                show_progress=false,
                alg_default_options(method)...,
                alg_specific_options(method)...,
            ),
            p,
        ]
    end

    raw_solutions = HC.solutions.(
        getindex.(reshape(result_full, size(parameter_values)...), 1)
    )

    # reshape back to the original shape
    return raw_solutions
end

"Add `padding_value` to `solutions` in case their number changes in parameter space."
function pad_solutions(solutions::Solutions(T); padding_value=NaN) where {T}
    Ls = length.(solutions)
    nvars = length(first(Iterators.flatten(solutions))) # the first point may have none
    max_N = maximum(Ls) # length to be fixed
    padded_solutions = deepcopy(solutions)
    for (i, s) in enumerate(solutions)
        if Ls[i] < max_N
            padded_solutions[i] = vcat(
                solutions[i], [padding_value * ones(nvars) for k in 1:(max_N - length(s))]
            )
        end
    end
    return padded_solutions
end

function newton(prob::HomotopyContinuationProblem, soln::OrderedDict)
    vars = substitute_all(prob.variables, soln)
    pars = substitute_all(prob.parameters, soln)

    return HC.newton(prob.system, vars, pars)
end

"""
    newton(res::Result, soln::OrderedDict)
    newton(res::Result; branch, index)

Run a newton solver on `prob::HomotopyContinuationProblem` starting from the solution `soln` (indexable by `branch` and `index`).
Any variables/parameters not present in `soln` are set to zero.
"""
newton(res::Result, soln::OrderedDict) = newton(res.problem, soln)
newton(res::Result; branch, index) = newton(res, res[index][branch])
