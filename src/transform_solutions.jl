"""
The position of `index` among `solutions`: `index` itself if it has one entry per
dimension, otherwise a single linear index.
"""
function solution_position(solutions::AbstractArray, index)
    length(index) == ndims(solutions) && return CartesianIndex(index)
    length(index) == 1 && return CartesianIndices(solutions)[only(index)]
    return error("Index $index undefined for a solution of size $(size(solutions))")
end

"""
$(TYPEDSIGNATURES)
Return an ordered dictionary specifying all variables and parameters of the solution
in `result` on `branch` at the position `index`.
"""
function get_single_solution(
    res::Result{D,S,P}; branch::Int, index
)::OrderedDict{Num,S} where {D,S,P}
    position = solution_position(res.solutions, index)

    vars = OrderedDict(zip(res.problem.variables, res.solutions[position][branch]))

    # collect the swept parameters required for this call
    swept_params = OrderedDict(
        key => res.swept_parameters[key][position[i]] for
        (i, key) in enumerate(keys(res.swept_parameters))
    )
    full_solution = merge(vars, swept_params, res.fixed_parameters)

    return OrderedDict{Num,S}(zip(keys(full_solution), values(full_solution)))
end

function get_single_solution(res::Result, index)
    return [
        get_single_solution(res; index=index, branch=b) for b in 1:length(res.solutions[1])
    ]
end

function get_variable_solutions(
    res::Result{D,S,P}; branch::Int, index
)::Vector{S} where {D,S,P}
    position = solution_position(res.solutions, index)

    sol = res.solutions[position][branch]

    # collect the swept parameters required for this call
    swept_params = [
        res.swept_parameters[key][position[i]] for
        (i, key) in enumerate(keys(res.swept_parameters))
    ]
    return vcat(sol, swept_params)
end

function _transform_solutions_chunk!(
    transformed::Array{VT,D},
    solutions::Array{Vector{Vector{S}},D},
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    realify::Bool,
    lo::Int,
    hi::Int,
) where {VT,D,S,F,P}
    cart = CartesianIndices(solutions)
    _vals = Vector{S}(undef, n_vars + n_pars)
    _rvals = realify ? Vector{real(S)}(undef, n_vars + n_pars) : nothing
    if func isa _SLPScalar
        ET = if !isnothing(_rvals)
            func.is_complex ? ComplexF64 : Float64
        else
            (func.is_complex || S <: Complex) ? ComplexF64 : Float64
        end
        interp = SLP.Interpreter(Vector{ET}, func.seq)
        out_buf = Vector{ET}(undef, 1)
        eval_buf = Vector{ET}(undef, func.nvars)
        for lin in lo:hi
            idx = cart[lin]
            @inbounds for i in 1:n_pars
                _vals[n_vars + i] = pars[i][idx[i]]
            end
            sols_idx = solutions[lin]
            tr_idx = transformed[lin]
            for (k, branch) in enumerate(branches)
                sol_b = sols_idx[branch]
                @inbounds for j in 1:n_vars
                    _vals[j] = sol_b[j]
                end
                if func.nvars > 0
                    if !isnothing(_rvals)
                        @inbounds for j in eachindex(_vals)
                            eval_buf[j] = ET(real(_vals[j]))
                        end
                    else
                        @inbounds for j in eachindex(_vals)
                            eval_buf[j] = ET(_vals[j])
                        end
                    end
                end
                SLP.execute!(out_buf, interp, eval_buf)
                tr_idx[k] = out_buf[1]
            end
        end
        return nothing
    end
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            _vals[n_vars + i] = pars[i][idx[i]]
        end
        sols_idx = solutions[lin]
        tr_idx = transformed[lin]
        for (k, branch) in enumerate(branches)
            sol_b = sols_idx[branch]
            @inbounds for j in 1:n_vars
                _vals[j] = sol_b[j]
            end
            if !isnothing(_rvals)
                @inbounds for j in eachindex(_vals)
                    _rvals[j] = real(_vals[j])
                end
                tr_idx[k] = func(_rvals)
            else
                tr_idx[k] = func(_vals)
            end
        end
    end
    return nothing
end

function _transform_solutions_kernel!(
    transformed::Array{VT,D},
    solutions::Array{Vector{Vector{S}},D},
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    realify::Bool,
) where {VT,D,S,F,P}
    n_pts = length(solutions)
    nt = min(Threads.nthreads(), n_pts)
    if nt <= 1
        _transform_solutions_chunk!(
            transformed, solutions, func, pars, n_vars, n_pars, branches, realify, 1, n_pts
        )
    else
        chunk = cld(n_pts, nt)
        Threads.@threads for tid in 1:nt
            lo = (tid - 1) * chunk + 1
            hi = min(tid * chunk, n_pts)
            lo <= hi && _transform_solutions_chunk!(
                transformed,
                solutions,
                func,
                pars,
                n_vars,
                n_pars,
                branches,
                realify,
                lo,
                hi,
            )
        end
    end
    return transformed
end

"""
$(TYPEDSIGNATURES)

Takes a `Result` object and a string `f` representing a Symbolics.jl expression.
Returns an array with the values of `f` evaluated for the respective solutions.
Additional substitution rules can be specified in `rules` in the format `("a" => val)` or `(a => val)`
"""
function transform_solutions(
    res::Result{D,S}, func; branches=1:branch_count(res), realify=false
) where {D,S}
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    probe = func(rand(Float64, n_vars + n_pars))
    vtype = isa(probe, Bool) ? BitVector : Vector{S}
    transformed = _similar(vtype, res; branches)
    return _transform_solutions_kernel!(
        transformed, res.solutions, func, pars, n_vars, n_pars, branches, realify
    )
end

function transform_solutions(res::Result, f::String; rules=Dict(), kwargs...)
    # a string is used as input
    # a macro would not "see" the user's namespace while the user's namespace does not "see" the variables
    func = _build_substituted(f, res; rules)
    return transform_solutions(res, func; kwargs...)
end

function transform_solutions(res::Result, fs::Vector{String}; kwargs...)
    return [transform_solutions(res, f; kwargs...) for f in fs]
end

# a simplified version meant to work with arrays of solutions
# cannot parse parameter values -- meant for time-dependent results
function transform_solutions(
    soln::Vector{T}, f::String, harm_eq::HarmonicEquation
) where {T}
    vars = remove_brackets(get_variables(harm_eq))
    transformed = Vector{T}(undef, length(soln))

    # parse the input with Symbolics
    expr = _parse_expression(f)

    rule(u) = Dict(zip(vars, u))

    transformed = map(
        x -> Symbolics.value(Symbolics.substitute(expr, rule(x); fold=Val{true}())), soln
    )
    return convert(T, transformed) # TODO is this necessary?
end
""" Parse `expr` into a Symbolics.jl expression, substitute with `rules` and build a function taking free_symbols """
function _build_substituted(expr::String, rules, free_symbols)
    declare_variable.(string.(free_symbols))
    parsed = _parse_expression(expr)
    sym_map, slp_vars, _ = _build_slp_sym_map(free_symbols, Num[], rules)
    slp_expr = _try_symbolic_to_slp(parsed, sym_map)
    if !isnothing(slp_expr)
        spec = SLP.SystemSpec(SLP.Expression[slp_expr], slp_vars, SLP.Expression[])
        is_cplx = _rules_has_complex(rules) || _expr_has_complex(parsed)
        return _SLPScalar(spec.eval_sequence, length(free_symbols), is_cplx)
    end
    subbed = substitute_all(parsed, rules)
    fn = Symbolics.build_function(subbed, free_symbols; expression=Val(false))
    return fn isa Tuple ? fn[1] : fn
end

""" Parse `expr` into a Symbolics.jl expression, substituting the fixed parameters of `res`
The resulting function takes in the values of the variables and swept parameters. """
function _build_substituted(expr, res::Result; rules=Dict())

    # define variables in rules in this namespace
    new_keys = declare_variable.(string.(keys(Dict(rules))))
    fixed_subs = merge(res.fixed_parameters, Dict(zip(new_keys, values(Dict(rules))))) # type unstable

    return _build_substituted(expr, fixed_subs, _free_symbols(res))
end

function _similar(type, res::Result; branches=1:branch_count(res))
    return [type(undef, length(branches)) for k in res.solutions]
end

"""
$(TYPEDSIGNATURES)

Return an array of bools to mark solutions in `res` which fall into `classes` but not `not_classes`.
Only `branches` are considered.
"""
function _get_mask(res, classes, not_classes=[]; branches=1:branch_count(res))
    classes == "all" && return fill(trues(length(branches)), size(res.solutions))
    bools = vcat(
        [res.classes[c] for c in _str_to_vec(classes)],
        [map(.!, res.classes[c]) for c in _str_to_vec(not_classes)],
    )
    #m = map( x -> [getindex(x, b) for b in [branches...]], map(.*, bools...))

    return m = map(x -> x[[branches...]], map(.*, bools...))
end

"""
$(TYPEDSIGNATURES)

Go over a solution and an equally-sized array (a "mask") of booleans.
true  -> solution unchanged
false -> changed to NaN (omitted from plotting)
"""
function _apply_mask(solns::Array{Vector{T}}, booleans) where {T}
    factors = replace.(booleans, 0 => NaN)
    return map(.*, solns, factors)
end
function _apply_mask(solns::Vector{Vector{Vector{T}}}, booleans) where {T}
    Nan_vector = NaN .* similar(solns[1][1])
    new_solns = [
        Vector{T}[booleans[i][j] ? solns[i][j] : Nan_vector for j in eachindex(solns[i])]
        for i in eachindex(solns)
    ]
    return new_solns
end

"""
    get_solutions(
        res::Result, x::String;
        branches=1:branch_count(res), realify=false, class=["stable"], not_class=[]
        )
    get_solutions(res::Result; branches=1:branch_count(res), class=["stable"], not_class=[])

Extract solution vectors from a `Result` object based on specified filtering criteria given
by the `class` keywords. The first method allows extracting a specific solution component by
name `x`. The second method returns complete solution vectors.

# Keyword arguments
- `branches=1:branch_count(res)`: Range of branches to include in the output
- `realify=false`: Whether to convert complex solutions to real form
- `class=["physical", "stable"]`: Array of classification labels to include
- `not_class=[]`: Array of classification labels to exclude

# Returns
Filtered solution vectors matching the specified criteria
"""
function get_solutions(
    res::Result,
    y::String;
    branches=1:branch_count(res),
    realify=false,
    class=["physical", "stable"],
    not_class=[],
)
    Y = transform_solutions(res, y; branches, realify)
    Y = _apply_mask(Y, _get_mask(res, class, not_class; branches))
    return Y
end

function get_solutions(
    res::Result; branches=1:branch_count(res), class=["physical", "stable"], not_class=[]
)
    Y = _apply_mask(res.solutions, _get_mask(res, class, not_class; branches))
    return Y
end

"""
    get_branches(
        res::Result, x::String;
        branches=1:branch_count(res), realify=false, class=["stable"], not_class=[]
        )
    get_solutions(res::Result; branches=1:branch_count(res), class=["stable"], not_class=[])

Extract solution vectors from a `Result` object based on specified filtering criteria given
by the `class` keywords. It allows extracting a specific solution component by
name `x`.

# Keyword arguments
- `branches=1:branch_count(res)`: Range of branches to include in the output
- `realify=true`: Whether to convert complex solutions to real form
- `class=["physical", "stable"]`: Array of classification labels to include
- `not_class=[]`: Array of classification labels to exclude

# Returns
Filtered vector of each branch matching the specified criteria
"""
function get_branches(
    res::Result,
    y::String;
    branches=1:branch_count(res),
    realify=true,
    class=["physical", "stable"],
    not_class=[],
)
    Y = _apply_mask(
        transform_solutions(res, y; branches, realify),
        _get_mask(res, class, not_class; branches),
    )
    if realify
        return map(idx -> real(getindex.(Y, idx)), eachindex(first(Y)))
    else
        return map(idx -> getindex.(Y, idx), eachindex(first(Y)))
    end
end

###
# TRANSFORMATIONS TO THE LAB frame
###

"""
    to_lab_frame(res::Result, x::Num, times; index::Int, branch::Int)
    to_lab_frame(soln::OrderedDict, res::Result, nat_var::Num, times)

Transform a solution into the lab frame (i.e., invert the harmonic ansatz) for the natural variable `x` for `times`. Pass `d(x, t, k)` for its `k`-th derivative.
For Krylov-Bogoliubov equations beyond first order, the natural variable follows from the
averaged variables by the near-identity transformation of the averaging, with the higher
harmonics it generates.
Either extract the solution from `res::Result` by `index` and `branch` or input `soln::OrderedDict` explicitly.
"""
function to_lab_frame(soln::OrderedDict, res::Result, nat_var::Num, times)
    var = if Symbolics.is_derivative(unwrap(nat_var))
        wrap(first(Symbolics.arguments(unwrap(nat_var))))
    else
        nat_var
    end
    # `A cos(ωt) + B sin(ωt)` is the real part of `(A + i B) e^{-iωt}`
    return real.(ansatz_trace(soln, res, var, QuestBase.count_derivatives(nat_var), times))
end
function to_lab_frame(res::Result, nat_var::Num, times; index::Int, branch::Int)
    return to_lab_frame(res[index][branch], res, nat_var, times)
end

"""
    to_lab_frame(res::Result, a::Complex{Num}, times; index::Int, branch::Int)
    to_lab_frame(soln::OrderedDict, res::Result, a::Complex{Num}, times)

The complex variable `a` at `times` in the lab frame,
``a(t) = \\sum (u + i v) e^{-i\\omega t}``. Pass `d(a, t, k)` for its `k`-th derivative.
"""
function to_lab_frame(soln::OrderedDict, res::Result, a::Complex{Num}, times)
    k = QuestBase.count_derivatives(a.re)
    part = k > 0 ? first(Symbolics.arguments(unwrap(a.re))) : unwrap(a.re)
    return ansatz_trace(soln, res, Num(only(Symbolics.arguments(part))), k, times)
end
function to_lab_frame(res::Result, a::Complex{Num}, times; index::Int, branch::Int)
    return to_lab_frame(res[index][branch], res, a, times)
end

"""
The `k`-th derivative of the ansatz ``\\sum (A + i B) e^{-i\\omega t}`` of `var` at `times`
for `soln`.
"""
function ansatz_trace(soln::OrderedDict, res::Result, var::Num, k, times)
    what = "transform a solution to the lab frame"
    eom = _harmonic_equation(res, what)
    _natural_equation(eom, what) # the harmonic ansatz is only invertible in the lab frame
    haskey(eom.ansatz, var) || error(
        "$var is not a natural variable of the system: $(join(keys(eom.ansatz), ", "))."
    )
    # the ansatz holds the harmonic variables with brackets, the solution without
    rules = Dict{Num,Any}(soln)
    for hv in eom.variables
        bare = remove_brackets(hv.symbol)
        haskey(soln, bare) && (rules[hv.symbol] = soln[bare])
    end
    value(x) = real(
        SymbolicUtils.unwrap_const(
            SymbolicUtils.unwrap(substitute_all(SymbolicUtils.unwrap(x), rules))
        ),
    )
    timetrace = zeros(ComplexF64, length(times))
    for c in eom.ansatz[var]
        ω = value(c.frequency)
        # each derivative multiplies the term by `-iω`
        amplitude = (-im * ω)^k * complex(value(c.cosine), value(c.sine))
        timetrace .+= amplitude .* cis.(-ω .* times)
    end
    return timetrace
end
