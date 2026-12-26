"""
    SteadyStateMethod

Abstract type for steady state methods.
"""
abstract type SteadyStateMethod end

"""
    HomotopyContinuationMethod

Abstract type for the steady state methods using HomotopyContinuation.jl.
"""
abstract type HomotopyContinuationMethod <: SteadyStateMethod end

"""
    TotalDegree

The Total Degree homotopy method performs a homotopy ``H(x, t) = γ t G(x) + (1-t) F(x)``
from the trivial polynomial system ``F(x) =xᵢ^{dᵢ} +aᵢ`` with the maximal degree ``dᵢ``
determined by the [Bezout bound](https://en.wikipedia.org/wiki/B%C3%A9zout%27s_theorem).
The method guarantees to find all solutions, however, it comes with a high computational cost.
See [HomotopyContinuation.jl](https://www.juliahomotopycontinuation.org/guides/totaldegree/)
for more information.

# Fields
$(TYPEDFIELDS)
"""
struct TotalDegree{T<:Complex,E<:HC.AbstractExecutor} <: HomotopyContinuationMethod
    """Complex multiplying factor of the start system G(x) for the homotopy."""
    gamma::T
    """Executor for path tracking (e.g. `ThreadedExecutor()`, `SerialExecutor()`)."""
    executor::E
    """Options for the tracker."""
    tracker_options::HomotopyContinuation.TrackerOptions
    """Options for the endgame."""
    endgame_options::HomotopyContinuation.EndgameOptions
    """Compilation mode (`HomotopyContinuation.CompileMode.T`)."""
    compile::HC.CompileMode.T
    """Seed for random number generation."""
    seed::UInt32

    function TotalDegree(;
        gamma::T=cis(2π * rand(Random.MersenneTwister(0xd8e5d8df))),
        executor::E=HC.ThreadedExecutor(),
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex,E<:HC.AbstractExecutor}
        return new{T,E}(gamma, executor, tracker_options, endgame_options, compile, seed)
    end
    function TotalDegree{T}(;
        gamma::Complex=cis(2π * rand(Random.MersenneTwister(0xd8e5d8df), T)),
        executor::E=HC.ThreadedExecutor(),
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex,E<:HC.AbstractExecutor}
        return new{T,E}(gamma, executor, tracker_options, endgame_options, compile, seed)
    end
end

"""
    Polyhedral

The Polyhedral homotopy method constructs a homotopy based on the polyhedral
structure of the polynomial system. It is more efficient than the Total Degree method for
sparse systems, meaning most of the coefficients are zero. It can be especially useful if
you don't need to find the zero solutions (`only_non_zero = true`), resulting in a speed up.
See [HomotopyContinuation.jl](https://www.juliahomotopycontinuation.org/guides/polyhedral/)
for more information.

# Fields
$(TYPEDFIELDS)
"""
struct Polyhedral{T<:Complex,E<:HC.AbstractExecutor} <: HomotopyContinuationMethod
    """Boolean indicating if only non-zero solutions are considered."""
    only_non_zero::Bool
    """Executor for path tracking (e.g. `ThreadedExecutor()`, `SerialExecutor()`)."""
    executor::E
    """Options for the tracker."""
    tracker_options::HomotopyContinuation.TrackerOptions
    """Options for the endgame."""
    endgame_options::HomotopyContinuation.EndgameOptions
    """Compilation mode (`HomotopyContinuation.CompileMode.T`)."""
    compile::HC.CompileMode.T
    """Seed for random number generation."""
    seed::UInt32

    function Polyhedral(;
        only_non_zero::Bool=false,
        executor::E=HC.ThreadedExecutor(),
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {E<:HC.AbstractExecutor}
        return new{ComplexF64,E}(
            only_non_zero, executor, tracker_options, endgame_options, compile, seed
        )
    end
    function Polyhedral{T}(;
        only_non_zero::Bool=false,
        executor::E=HC.ThreadedExecutor(),
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex,E<:HC.AbstractExecutor}
        return new{T,E}(
            only_non_zero, executor, tracker_options, endgame_options, compile, seed
        )
    end
end

_precision(::TotalDegree{T}) where {T} = T
_precision(::Polyhedral{T}) where {T} = T

"""
    WarmUp

The Warm Up method prepares a warmup system with the Total Degree method using the parameter
at `index` perturbed by `perturbation_size`. The warmup system is used to perform a homotopy
using all other systems in the parameter sweep. It is very efficient for systems with minimal
bifurcation in the parameter sweep. The Warm Up method should in theory guarantee to find all
solutions, however, if the `start_parameters` is not proper (to close to the real line)
it could miss some solutions. Without explicit `start_parameters`, each one is drawn as a
random complex number on the scale of the largest magnitude that parameter takes in the sweep.

See[HomotopyContinuation.jl](https://www.juliahomotopycontinuation.org/guides/many-systems/)
for more information.

# Fields
$(TYPEDFIELDS)
"""
struct WarmUp{T<:Complex,M<:HomotopyContinuationMethod,E<:HC.AbstractExecutor} <:
       HomotopyContinuationMethod
    """Method used for the warmup system."""
    warm_up_method::M
    """Start parameters."""
    start_parameters::Vector{T}
    """Executor for path tracking (e.g. `ThreadedExecutor()`, `SerialExecutor()`)."""
    executor::E
    """Check if zero is a root."""
    check_zero::Bool
    """Options for the tracker."""
    tracker_options::HomotopyContinuation.TrackerOptions
    """Options for the endgame."""
    endgame_options::HomotopyContinuation.EndgameOptions
    """Compilation mode (`HomotopyContinuation.CompileMode.T`)."""
    compile::HC.CompileMode.T
    """Seed for random number generation."""
    seed::UInt32

    function WarmUp(;
        warm_up_method::M=TotalDegree(),
        start_parameters::Vector=Vector{_precision(warm_up_method)}(),
        executor::E=HC.ThreadedExecutor(),
        check_zero::Bool=true,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {M<:Union{TotalDegree,Polyhedral},E<:HC.AbstractExecutor}
        T1 = eltype(start_parameters)
        T2 = _precision(warm_up_method)
        params = if T1 != T2
            @warn "The start parameters and the method parameters do not match.
            The start parameters are converted to the method parameters."
            Vector{T2}(start_parameters)
        else
            start_parameters
        end
        return new{T2,M,E}(
            warm_up_method,
            params,
            executor,
            check_zero,
            tracker_options,
            endgame_options,
            compile,
            seed,
        )
    end
    function WarmUp{T}(;
        warm_up_method::M=Polyhedral{T}(),
        start_parameters::Vector=Vector{T}(),
        executor::E=HC.ThreadedExecutor(),
        check_zero::Bool=true,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex,M<:Union{TotalDegree,Polyhedral},E<:HC.AbstractExecutor}
        return new{T,M,E}(
            warm_up_method,
            start_parameters,
            executor,
            check_zero,
            tracker_options,
            endgame_options,
            compile,
            seed,
        )
    end
end

"""
    executor(method::SteadyStateMethod) -> HomotopyContinuation.AbstractExecutor

Returns the executor used for path tracking.
"""
executor(method::HomotopyContinuationMethod) = method.executor

"""
    tracker(method::SteadyStateMethod) -> HomotopyContinuation.TrackerOptions

Returns the tracker options for the given method. See `HomotopyContinuation.TrackerOptions`
for the available options.
"""
tracker(method::HomotopyContinuationMethod) = method.tracker_options

"""
    endgame(method::SteadyStateMethod) -> HomotopyContinuation.EndgameOptions

Returns the endgame options for the given method. See `HomotopyContinuation.EndgameOptions`
for the available options.
"""
endgame(method::HomotopyContinuationMethod) = method.endgame_options

"""
    compile(method::SteadyStateMethod) -> HomotopyContinuation.CompileMode.T

Returns the compilation mode for the given method (`CompileMode.INTERPRETED`,
`CompileMode.COMPILED`, or `CompileMode.COMPILED_ALL`).
"""
compile(method::HomotopyContinuationMethod) = method.compile

"""
    seed(method::SteadyStateMethod) -> UInt32

Returns the seed for random number generation for the given method.
"""
seed(method::HomotopyContinuationMethod) = method.seed

function _hc_algorithm(method::TotalDegree)
    return HC.TotalDegree(;
        tracker_options=tracker(method), endgame_options=endgame(method)
    )
end

function _hc_algorithm(method::Polyhedral)
    return HC.Polyhedral(;
        only_torus=method.only_non_zero,
        tracker_options=tracker(method),
        endgame_options=endgame(method),
    )
end

function _hc_system(problem, method::HomotopyContinuationMethod)
    mode = compile(method)
    mode == HC.CompileMode.INTERPRETED && return problem.system
    return HC.System(
        collect(HC.expressions(problem.system));
        variables=collect(HC.variables(problem.system)),
        parameters=collect(HC.parameters(problem.system)),
        compile=mode,
    )
end

"""
    alg_default_options(method::SteadyStateMethod) -> NamedTuple

Returns a named tuple of default run options for the given method.
"""
function alg_default_options(method::HomotopyContinuationMethod)
    return (executor=executor(method), seed=seed(method))
end

"""
    Base.show(io::IO, m::WarmUp)

Displays information about the Warm Up method.
"""
function Base.show(io::IO, m::WarmUp)
    println(io, "$(typeof(m)) method:")
    println(io, "Executor:          ", executor(m))
    println(io, "Compile:           ", compile(m))
    return println(io, "Seed:              ", seed(m))
end

"""
    Base.show(io::IO, m::TotalDegree)

Displays information about the Total Degree method.
"""
function Base.show(io::IO, m::TotalDegree)
    println(io, "$(typeof(m)) method:")
    println(io, "Gamma:    ", m.gamma)
    println(io, "Executor: ", executor(m))
    println(io, "Compile:  ", compile(m))
    return println(io, "Seed:     ", seed(m))
end

"""
    Base.show(io::IO, m::Polyhedral)

Displays information about the Polyhedral method.
"""
function Base.show(io::IO, m::Polyhedral)
    println(io, "$(typeof(m)) method:")
    println(io, "Zero solutions: ", !m.only_non_zero)
    println(io, "Executor:       ", executor(m))
    println(io, "Compile:        ", compile(m))
    return println(io, "Seed:           ", seed(m))
end
