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

function _quadrature_pairs(problem::HomotopyContinuationProblem)
    eom = source(problem)
    eom isa HarmonicEquation || return Tuple{Int,Int}[]
    hvars = eom.variables
    pairs = Tuple{Int,Int}[]
    for (i, hv) in enumerate(hvars)
        hv.kind == CosineQuadrature || continue
        j = findfirst(
            hv2 ->
                hv2.kind == SineQuadrature &&
                isequal(hv2.natural_variable, hv.natural_variable) &&
                isequal(hv2.ω, hv.ω),
            hvars,
        )
        isnothing(j) || push!(pairs, (i, j))
    end
    return pairs
end

function _complex_coordinate_system(sys::HC.System, pairs::Vector{Tuple{Int,Int}})
    vars_uv = HC.variables(sys)
    vars_zw = copy(vars_uv)
    subs_pairs = Pair{HC.Variable,HC.Expression}[]
    for (k, (i, j)) in enumerate(pairs)
        zk = HC.Variable(:__hc_z, k)
        wk = HC.Variable(:__hc_w, k)
        vars_zw[i] = zk
        vars_zw[j] = wk
        push!(subs_pairs, vars_uv[i] => (zk + wk) / 2)
        push!(subs_pairs, vars_uv[j] => (zk - wk) / (2im))
    end
    exprs_zw = [HC.expand(HC.subs(e, subs_pairs...)) for e in sys.expressions]
    comb_zw = copy(exprs_zw)
    for (i, j) in pairs
        comb_zw[i] = HC.expand(exprs_zw[i] + im * exprs_zw[j])
        comb_zw[j] = HC.expand(exprs_zw[i] - im * exprs_zw[j])
    end
    return HC.System(comb_zw; variables=vars_zw, parameters=HC.parameters(sys))
end

function _from_complex_coordinates(
    sols::Vector{<:AbstractVector}, pairs::Vector{Tuple{Int,Int}}
)
    return map(sols) do s
        out = copy(s)
        for (i, j) in pairs
            zk, wk = s[i], s[j]
            out[i] = (zk + wk) / 2
            out[j] = (zk - wk) / (2im)
        end
        return out
    end
end

"Uses HomotopyContinuation to solve `problem` at specified `parameter_values`."
function _get_raw_solution(
    problem::HomotopyContinuationProblem, method::WarmUp, parameter_values; show_progress
)
    warm_up_method = method.warm_up_method

    start_parameters = if isempty(method.start_parameters)
        random_start_parameters(parameter_values)
    else
        method.start_parameters
    end

    use_complex = warm_up_method isa Polyhedral && warm_up_method.complex_coordinates
    pairs = use_complex ? _quadrature_pairs(problem) : Tuple{Int,Int}[]
    solve_sys =
        isempty(pairs) ? problem.system : _complex_coordinate_system(problem.system, pairs)

    warmup_result = HC.solve(
        solve_sys;
        start_system=method_symbol(warm_up_method),
        target_parameters=start_parameters,
        show_progress,
        alg_default_options(warm_up_method)...,
        alg_specific_options(warm_up_method)...,
    )
    start_sols = HC.solutions(warmup_result)
    if !isempty(pairs)
        start_sols = _from_complex_coordinates(start_sols, pairs)
    end

    result_full = HC.solve(
        problem.system,
        start_sols;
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
    use_complex = method isa Polyhedral && method.complex_coordinates
    pairs = use_complex ? _quadrature_pairs(problem) : Tuple{Int,Int}[]
    solve_sys =
        isempty(pairs) ? problem.system : _complex_coordinate_system(problem.system, pairs)

    for i in eachindex(parameter_values) # do NOT thread this
        p = parameter_values[i]
        isnothing(bar) || ProgressMeter.next!(bar)
        result_full[i] = [
            HC.solve(
                solve_sys;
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
    if !isempty(pairs)
        raw_solutions = map(s -> _from_complex_coordinates(s, pairs), raw_solutions)
    end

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
