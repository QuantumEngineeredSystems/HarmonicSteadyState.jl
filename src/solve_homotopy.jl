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

"Uses HomotopyContinuation to solve `problem` at specified `parameter_values`."
function _get_raw_solution(
    problem::HomotopyContinuationProblem, method::WarmUp, parameter_values; show_progress
)
    warm_up_method = method.warm_up_method
    sys = _hc_system(problem, method)

    start_parameters = if isempty(method.start_parameters)
        random_start_parameters(parameter_values)
    else
        method.start_parameters
    end

    warmup_solution = HC.solve(
        HC.fix_parameters(sys, start_parameters),
        _hc_algorithm(warm_up_method);
        show_progress,
        alg_default_options(warm_up_method)...,
    )

    targets_vec = vec(parameter_values)
    sweep_alg = HC.ParameterSweep(
        HC.solutions(warmup_solution),
        start_parameters => targets_vec;
        transform_result=(r, _) -> HC.solutions(r),
        tracker_options=tracker(method),
        endgame_options=endgame(method),
    )
    raw_vec = HC.solve(sys, sweep_alg; show_progress, alg_default_options(method)...)
    raw_solutions = reshape(raw_vec, size(parameter_values)...)

    if method.check_zero
        Threads.@threads for i in eachindex(parameter_values)
            any(is_zero.(raw_solutions[i])) && continue
            p = parameter_values[i]
            zero_root = HC.newton(sys, zeros(ComplexF64, length(problem.variables)), p)
            if HC.is_success(zero_root) &&
                is_zero(zero_root.x) &&
                LinearAlgebra.rank(HC.jacobian(sys, zero_root.x, p)) ==
                length(problem.variables)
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
    sys = _hc_system(problem, method)
    alg = _hc_algorithm(method)
    run_opts = alg_default_options(method)
    result_full = Vector{Vector{Vector{ComplexF64}}}(undef, length(parameter_values))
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
        res = HC.solve(HC.fix_parameters(sys, p), alg; show_progress=false, run_opts...)
        result_full[i] = HC.solutions(res)
    end

    return reshape(result_full, size(parameter_values)...)
end

"Add `padding_value` to `solutions` in case their number changes in parameter space."
function pad_solutions(solutions::Solutions(T); padding_value=NaN) where {T}
    max_N = maximum(length, solutions)
    all(s -> length(s) == max_N, solutions) && return solutions
    first_nonempty = findfirst(!isempty, solutions)
    nvars = length(solutions[first_nonempty][1])
    pad_vec = fill(convert(T, padding_value), nvars)
    padded_solutions = similar(solutions)
    for i in eachindex(solutions)
        s = solutions[i]
        if length(s) < max_N
            padded = Vector{Vector{T}}(undef, max_N)
            copyto!(padded, 1, s, 1, length(s))
            for k in (length(s) + 1):max_N
                padded[k] = copy(pad_vec)
            end
            padded_solutions[i] = padded
        else
            padded_solutions[i] = s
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
