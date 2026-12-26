"""
    get_steady_states(
        prob::HomotopyContinuationProblem,
        method=WarmUp();
        executor=HomotopyContinuation.ThreadedExecutor(),
        seed=0xd8e5d8df,
        compile=HomotopyContinuation.CompileMode.INTERPRETED,
        coordinates=AUTO_COORDINATES,
        show_progress=true,
        sorting=:nearest,
        classify_default=true,
        verbose=false,
    )

Solves `prob` with `method` (`WarmUp`, `Monodromy`, `TotalDegree`, or `Polyhedral`) over the
ranges specified by `swept_parameters`, keeping `fixed_parameters` constant. `WarmUp` and
`Monodromy` solve one generic fiber and sweep via parameter homotopy; `TotalDegree` and
`Polyhedral` solve each grid point independently.

### Keyword arguments
- `executor`: `HomotopyContinuation.AbstractExecutor` used for path tracking (default:
  `ThreadedExecutor()`).
- `seed`: integer seed in `0:typemax(UInt32)` passed to `HomotopyContinuation.RunSettings`
  and used for local random draws without mutating global RNG state.
- `compile`: `HomotopyContinuation.CompileMode.T` (`INTERPRETED`, `COMPILED`, or
  `COMPILED_ALL`). Ignored on `GPUExecutor`, which compiles device kernels directly.
- `coordinates`: [`CoordinateMode`](@ref) consulted by `Polyhedral` fiber solves (default:
  `AUTO_COORDINATES`).
- `show_progress`: indicate whether a progress bar should be displayed.
- `sorting`: branch-sorting strategy (`:nearest`, `:hilbert`, or `:none`).
- `classify_default`: if `true`, run the default solution classification.
- `jacobian_backend` (on `HarmonicEquation` methods): an ADTypes backend such as
  `AutoForwardDiff()` to differentiate the harmonic equations.
"""
function get_steady_states(
    prob::HomotopyContinuationProblem,
    method::_SteadyStateSolver=WarmUp();
    executor::HC.AbstractExecutor=HC.ThreadedExecutor(),
    seed::Integer=DEFAULT_SEED,
    compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
    coordinates::CoordinateMode=AUTO_COORDINATES,
    show_progress::Bool=true,
    sorting::Symbol=:nearest,
    classify_default::Bool=true,
    verbose::Bool=false,
)
    sorting in (:nearest, :hilbert, :none) || throw(
        ArgumentError(
            "Unsupported sorting strategy `$sorting`; expected `:nearest`, `:hilbert`, or `:none`.",
        ),
    )
    run = HC.RunSettings(; executor, seed, show_progress)
    return _get_steady_states(
        prob, method, run, compile, coordinates, sorting, classify_default, verbose
    )
end

function _get_steady_states(
    prob::HomotopyContinuationProblem,
    method::Monodromy,
    run::HC.RunSettings{E},
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
    sorting::Symbol,
    classify_default::Bool,
    verbose::Bool,
) where {E<:HC.AbstractExecutor}
    return _get_steady_states(
        prob, WarmUp(method), run, compile, coordinates, sorting, classify_default, verbose
    )
end

function _get_steady_states(
    prob::HomotopyContinuationProblem,
    method::_SteadyStateSolver,
    run::HC.RunSettings{E},
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
    sorting::Symbol,
    classify_default::Bool,
    verbose::Bool,
) where {E<:HC.AbstractExecutor}
    # make sure the variables are in our namespace to make them accessible later
    declare_variables(prob)

    swept_parameters = prob.swept_parameters
    fixed_parameters = prob.fixed_parameters

    unique_fixed, input_array = _prepare_input_params(
        prob, swept_parameters, fixed_parameters
    )
    verbose && @info "Find solutions"
    solutions = _solve_solutions(prob, method, input_array, run, compile, coordinates)

    result = Result(
        solutions,
        swept_parameters,
        unique_fixed,
        prob,
        Dict{String,Array{BitVector,ndims(solutions)}}(),
        zeros(Int64, size(solutions)...),
        prob.jacobian,
        HC.seed(run),
    )

    verbose && @info "Sort solutions"
    if sorting != :none
        _sort_solutions!(result, sorting, HC.show_progress(run))
    end

    verbose && @info "Classify solutions"
    classify_default ? _classify_default!(result) : nothing

    return result
end

function _solve_eom_steady_states(
    eom::HarmonicEquation,
    method::_SteadyStateSolver,
    swept::OrderedDict{Num,Vector{T}},
    fixed::OrderedDict{Num,T},
    jacobian_backend,
    run::HC.RunSettings{E},
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
    sorting::Symbol,
    classify_default::Bool,
    verbose::Bool,
) where {T<:Number,E<:HC.AbstractExecutor}
    prob = _build_problem(eom, swept, fixed, true, jacobian_backend)
    return _get_steady_states(
        prob, method, run, compile, coordinates, sorting, classify_default, verbose
    )
end

function get_steady_states(
    eom::HarmonicEquation,
    method::_SteadyStateSolver,
    @nospecialize(swept),
    @nospecialize(fixed);
    jacobian_backend=nothing,
    executor::HC.AbstractExecutor=HC.ThreadedExecutor(),
    seed::Integer=DEFAULT_SEED,
    compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
    coordinates::CoordinateMode=AUTO_COORDINATES,
    show_progress::Bool=true,
    sorting::Symbol=:nearest,
    classify_default::Bool=true,
    verbose::Bool=false,
)
    sorting in (:nearest, :hilbert, :none) || throw(
        ArgumentError(
            "Unsupported sorting strategy `$sorting`; expected `:nearest`, `:hilbert`, or `:none`.",
        ),
    )
    raw_sw = _to_ordered_dict(swept)
    raw_fx = _to_ordered_dict(fixed)
    T = parameter_type(raw_sw, raw_fx)
    run = HC.RunSettings(; executor, seed, show_progress)
    if T === Float64
        swept_p, fixed_p = _promote_types_typed(Float64, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom,
            method,
            swept_p,
            fixed_p,
            jacobian_backend,
            run,
            compile,
            coordinates,
            sorting,
            classify_default,
            verbose,
        )
    elseif T === ComplexF64
        swept_p, fixed_p = _promote_types_typed(ComplexF64, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom,
            method,
            swept_p,
            fixed_p,
            jacobian_backend,
            run,
            compile,
            coordinates,
            sorting,
            classify_default,
            verbose,
        )
    else
        swept_p, fixed_p = _promote_types_typed(T, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom,
            method,
            swept_p,
            fixed_p,
            jacobian_backend,
            run,
            compile,
            coordinates,
            sorting,
            classify_default,
            verbose,
        )
    end
end
function get_steady_states(eom::HarmonicEquation, pairs::Union{Dict,OrderedDict}; kwargs...)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, swept, fixed; kwargs...)
end
function get_steady_states(
    eom::HarmonicEquation,
    method::_SteadyStateSolver,
    pairs::Union{Dict,OrderedDict};
    kwargs...,
)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, method, swept, fixed; kwargs...)
end
function get_steady_states(
    eom::HarmonicEquation,
    @nospecialize(swept),
    @nospecialize(fixed);
    jacobian_backend=nothing,
    executor::HC.AbstractExecutor=HC.ThreadedExecutor(),
    seed::Integer=DEFAULT_SEED,
    compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
    coordinates::CoordinateMode=AUTO_COORDINATES,
    show_progress::Bool=true,
    sorting::Symbol=:nearest,
    classify_default::Bool=true,
    verbose::Bool=false,
)
    return get_steady_states(
        eom,
        WarmUp(),
        swept,
        fixed;
        jacobian_backend,
        executor,
        seed,
        compile,
        coordinates,
        show_progress,
        sorting,
        classify_default,
        verbose,
    )
end

function _solve_solutions(
    prob,
    method,
    input_array,
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode=AUTO_COORDINATES,
)
    raw = _solve_sweep(prob, method, input_array, run, compile, coordinates)

    if all(isempty, raw)
        @warn "No solutions found!"
        return raw
    else
        return pad_solutions(raw)
    end
end

function _solve_solutions(prob, method, input_array; show_progress::Bool=true)
    run = HC.RunSettings(; seed=DEFAULT_SEED, show_progress)
    return _solve_solutions(
        prob, method, input_array, run, HC.CompileMode.INTERPRETED, AUTO_COORDINATES
    )
end

"""
Reorder EACH ELEMENT of `a` to match the index permutation `order`.
If length(order) < length(array), the remaining positions are kept.
"""
