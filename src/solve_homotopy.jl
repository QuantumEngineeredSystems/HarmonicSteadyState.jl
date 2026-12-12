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

function _find_monodromy_seeds(
    sys::HC.System, p0::Vector{ComplexF64}, n_attempts::Int, rng::Random.AbstractRNG
)
    F_eval = HC.CompiledSystem(sys)
    n = length(HC.variables(sys))
    u = zeros(ComplexF64, n)
    U = zeros(ComplexF64, n, n)
    seeds = Vector{ComplexF64}[]
    scales = (0.5, 1.5, 3.0)
    per_scale = max(1, cld(n_attempts, length(scales)))
    for scale in scales, _ in 1:per_scale
        x = scale .* randn(rng, ComplexF64, n)
        for _ in 1:30
            HC.evaluate_and_jacobian!(u, U, F_eval, x, p0)
            sqrt(sum(abs2, u)) < 1e-10 && break
            F_lu = lu!(copy(U); check=false)
            LinearAlgebra.issuccess(F_lu) || break
            dx = F_lu \ u
            all(isfinite, dx) || break
            dn = sqrt(sum(abs2, dx))
            x .-= (dn > 1.0 ? 1.0 / dn : 1.0) .* dx
        end
        HC.evaluate!(u, F_eval, x, p0)
        if all(isfinite, x) &&
            sqrt(sum(abs2, u)) < 1e-8 &&
            sqrt(sum(abs2, x)) > 1e-6 &&
            all(s -> sqrt(sum(abs2, s .- x)) > 1e-4, seeds)
            push!(seeds, copy(x))
        end
    end
    return seeds
end

function _expand_group_orbit(sols::Vector{Vector{ComplexF64}}, group_action)
    isnothing(group_action) && return sols
    ga = group_action isa HC.GroupActions ? group_action : HC.GroupActions(group_action)
    expanded = Vector{ComplexF64}[]
    add_unique!(v) =
        if all(e -> sqrt(sum(abs2, e .- v)) > 1e-6, expanded)
            push!(expanded, v)
        end
    for s in sols
        add_unique!(s)
        HC.apply_actions(ga, s) do img
            add_unique!(ComplexF64.(img))
            return false
        end
    end
    return expanded
end

function _solve_monodromy_warmup(
    sys::HC.System, method::Monodromy, start_parameters::Vector{ComplexF64}; show_progress
)
    p0 = if isempty(method.start_parameters)
        start_parameters
    else
        ComplexF64.(method.start_parameters)
    end
    rng = Random.MersenneTwister(seed(method))
    seeds = if isempty(method.start_solutions)
        _find_monodromy_seeds(sys, p0, method.n_seed_attempts, rng)
    else
        ComplexF64[ComplexF64.(s) for s in method.start_solutions]
    end
    p_scale = map(v -> iszero(v) ? 1.0 : abs(v), p0)
    sampler(p) = randn(ComplexF64, length(p)) .* p_scale

    kw = Dict{Symbol,Any}(
        :show_progress => show_progress,
        :threading => thread(method),
        :tracker_options => tracker(method),
        :compile => compile(method),
        :seed => seed(method),
        :max_loops_no_progress => method.max_loops_no_progress,
        :parameter_sampler => sampler,
    )
    if !isnothing(method.target_solutions_count)
        kw[:target_solutions_count] = method.target_solutions_count
    end
    if !isnothing(method.group_action)
        if method.group_action isa AbstractVector
            kw[:group_actions] = method.group_action
        else
            kw[:group_action] = method.group_action
        end
        kw[:equivalence_classes] = method.equivalence_classes
    end

    mono_res = if isempty(seeds)
        # Fall back to HC's built-in linear-parameter seeder
        HC.monodromy_solve(sys; kw...)
    else
        HC.monodromy_solve(sys, seeds, p0; kw...)
    end
    sols = Vector{ComplexF64}[ComplexF64.(s) for s in HC.solutions(mono_res)]
    if !isnothing(method.group_action) && method.equivalence_classes
        sols = _expand_group_orbit(sols, method.group_action)
    end
    p_used = isempty(seeds) ? ComplexF64.(HC.parameters(mono_res)) : p0
    return sols, p_used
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

    start_sols, p_start = if warm_up_method isa Monodromy
        _solve_monodromy_warmup(problem.system, warm_up_method, start_parameters; show_progress)
    else
        warmup_solution = HC.solve(
            problem.system;
            start_system=method_symbol(warm_up_method),
            target_parameters=start_parameters,
            show_progress,
            alg_default_options(warm_up_method)...,
            alg_specific_options(warm_up_method)...,
        )
        (HC.solutions(warmup_solution), start_parameters)
    end

    result_full = HC.solve(
        problem.system,
        start_sols;
        start_parameters=p_start,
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

function _get_raw_solution(
    problem::HomotopyContinuationProblem, method::Monodromy, parameter_values; show_progress
)
    wu = WarmUp(;
        warm_up_method=method,
        start_parameters=method.start_parameters,
        thread=thread(method),
        tracker_options=tracker(method),
        endgame_options=endgame(method),
        compile=compile(method),
        seed=seed(method),
    )
    return _get_raw_solution(problem, wu, parameter_values; show_progress)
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
