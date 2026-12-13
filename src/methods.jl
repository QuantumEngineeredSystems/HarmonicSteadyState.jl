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
    """Transform cosine/sine quadrature pairs to complex coordinates `z = u + i v`,
    `w = u - i v` before constructing the polyhedral homotopy, reducing the mixed volume."""
    complex_coordinates::Bool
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
        complex_coordinates::Bool=true,
        executor::E=HC.ThreadedExecutor(),
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {E<:HC.AbstractExecutor}
        return new{ComplexF64,E}(
            only_non_zero,
            complex_coordinates,
            executor,
            tracker_options,
            endgame_options,
            compile,
            seed,
        )
    end
    function Polyhedral{T}(;
        only_non_zero::Bool=false,
        complex_coordinates::Bool=true,
        executor::E=HC.ThreadedExecutor(),
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex,E<:HC.AbstractExecutor}
        return new{T,E}(
            only_non_zero,
            complex_coordinates,
            executor,
            tracker_options,
            endgame_options,
            compile,
            seed,
        )
    end
end

"""
    Monodromy

Find the generic fiber of a parameterized polynomial system by monodromy loops in
parameter space, then track the discovered solutions to the target parameter sweep.
Can be used standalone in `get_steady_states(prob, Monodromy(...))` or as the
`warm_up_method` of [`WarmUp`](@ref).

When `start_solutions` is empty, seeds are found automatically via damped Newton
iterations from random complex initial guesses (falling back to HC's linear-parameter
seeder if none converge).

Pass `group_actions` as a function `x -> y` or a tuple of generator functions
`(g1, g2, ...)` matching `HomotopyContinuation.Monodromy` to quotient by exact
symmetries during monodromy and reconstruct the full orbits afterward.

# Fields
$(TYPEDFIELDS)
"""
struct Monodromy{T<:Complex,GA,E<:HC.AbstractExecutor} <: HomotopyContinuationMethod
    """Optional seed solutions at `start_parameters`."""
    start_solutions::Vector{Vector{T}}
    """Optional base parameters for monodromy loops."""
    start_parameters::Vector{T}
    """Optional symmetry group generators (function or tuple of functions mapping a point to a point)."""
    group_actions::GA
    """When `group_actions` is provided, track one representative per equivalence class."""
    equivalence_classes::Bool
    """Known generic root count to stop monodromy early once reached (`typemax(Int)` for auto)."""
    target_solutions_count::Int
    """Maximum number of monodromy loops without finding a new solution."""
    max_loops_no_progress::Int
    """Number of random damped-Newton attempts when auto-seeding (`start_solutions` empty)."""
    n_seed_attempts::Int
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

    function Monodromy(;
        start_solutions::Vector{<:AbstractVector}=Vector{ComplexF64}[],
        start_parameters::Vector=ComplexF64[],
        group_actions::GA=(),
        equivalence_classes::Bool=true,
        target_solutions_count::Int=typemax(Int),
        max_loops_no_progress::Int=10,
        n_seed_attempts::Int=30,
        executor::E=HC.ThreadedExecutor(),
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {GA,E<:HC.AbstractExecutor}
        sols = Vector{ComplexF64}[ComplexF64.(s) for s in start_solutions]
        pars = ComplexF64[ComplexF64(p) for p in start_parameters]
        return new{ComplexF64,GA,E}(
            sols,
            pars,
            group_actions,
            equivalence_classes,
            target_solutions_count,
            max_loops_no_progress,
            n_seed_attempts,
            executor,
            tracker_options,
            endgame_options,
            compile,
            seed,
        )
    end
end

_precision(::TotalDegree{T}) where {T} = T
_precision(::Polyhedral{T}) where {T} = T
_precision(::Monodromy{T}) where {T} = T

"""
    DecoupledHomotopy(coupling_parameters; kwargs...)

Solve a coupled multi-oscillator system by setting `coupling_parameters` to zero,
solving each independent block with `block_method`, taking the Cartesian product of
block solutions, and tracking a parameter homotopy to turn the coupling back on.
Can be used standalone in `get_steady_states(prob, DecoupledHomotopy(...))` or as the
`warm_up_method` of [`WarmUp`](@ref).

When `group_actions` is provided (a function `x -> y` or a tuple of generator functions
for a finite symmetry group of the system), the decoupled Cartesian product is reduced
to one representative per orbit before tracking and full orbits are reconstructed from
converged endpoints, preserving 100% completeness while cutting path tracks by the
group order.

When `streaming=true` (default), the coupling homotopy streams start points in batches
without materializing all Cartesian-product start vectors or `PathResult` structs in
memory.

# Fields
$(TYPEDFIELDS)
"""
struct DecoupledHomotopy{
    T<:Complex,BM<:Union{TotalDegree{T},Polyhedral{T}},GA,E<:HC.AbstractExecutor
} <: HomotopyContinuationMethod
    """Coupling parameters set to zero to decouple the system into independent blocks."""
    coupling_parameters::Vector{Num}
    """Method used to solve each decoupled block."""
    block_method::BM
    """Optional start parameters (in the order of `problem.parameters`)."""
    start_parameters::Vector{T}
    """Optional symmetry group generators (function or tuple of functions mapping a point to a point)."""
    group_actions::GA
    """Stream coupling homotopy tracks in batches to avoid materializing all start points."""
    streaming::Bool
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

    function DecoupledHomotopy(
        coupling_parameters::AbstractVector{<:Num};
        block_method::BM=Polyhedral(),
        start_parameters::Vector=Vector{_precision(block_method)}(),
        group_actions::GA=(),
        streaming::Bool=true,
        executor::E=HC.ThreadedExecutor(),
        check_zero::Bool=true,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {BM<:Union{TotalDegree,Polyhedral},GA,E<:HC.AbstractExecutor}
        isempty(coupling_parameters) && throw(
            ArgumentError("`coupling_parameters` must contain at least one parameter.")
        )
        T = _precision(block_method)
        start_params =
            eltype(start_parameters) == T ? start_parameters : Vector{T}(start_parameters)
        return new{T,BM,GA,E}(
            Num[coupling_parameters...],
            block_method,
            start_params,
            group_actions,
            streaming,
            executor,
            check_zero,
            tracker_options,
            endgame_options,
            compile,
            seed,
        )
    end
end

function DecoupledHomotopy(coupling_parameter::Num; kwargs...)
    return DecoupledHomotopy(Num[coupling_parameter]; kwargs...)
end

_precision(::DecoupledHomotopy{T}) where {T} = T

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
struct WarmUp{
    T<:Complex,
    M<:Union{TotalDegree{T},Polyhedral{T},Monodromy{T},DecoupledHomotopy{T}},
    E<:HC.AbstractExecutor,
} <: HomotopyContinuationMethod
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
    ) where {
        M<:Union{TotalDegree,Polyhedral,Monodromy,DecoupledHomotopy},
        E<:HC.AbstractExecutor,
    }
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
    ) where {
        T<:Complex,
        M<:Union{TotalDegree{T},Polyhedral{T},Monodromy{T},DecoupledHomotopy{T}},
        E<:HC.AbstractExecutor,
    }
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
    println(io, "Complex coords: ", m.complex_coordinates)
    println(io, "Executor:       ", executor(m))
    println(io, "Compile:        ", compile(m))
    return println(io, "Seed:           ", seed(m))
end

"""
    Base.show(io::IO, m::Monodromy)

Displays information about the Monodromy method.
"""
function Base.show(io::IO, m::Monodromy)
    println(io, "$(typeof(m)) method:")
    println(
        io,
        "Target count:   ",
        m.target_solutions_count == typemax(Int) ? "auto" : m.target_solutions_count,
    )
    println(io, "Max no-prog:    ", m.max_loops_no_progress)
    println(io, "Group actions:  ", m.group_actions !== ())
    println(io, "Executor:       ", executor(m))
    println(io, "Compile:        ", compile(m))
    return println(io, "Seed:           ", seed(m))
end

"""
    Base.show(io::IO, m::DecoupledHomotopy)

Displays information about the DecoupledHomotopy method.
"""
function Base.show(io::IO, m::DecoupledHomotopy)
    println(io, "$(typeof(m)) method:")
    println(io, "Coupling:       ", m.coupling_parameters)
    println(io, "Block method:   ", typeof(m.block_method))
    println(io, "Group actions:  ", m.group_actions !== ())
    println(io, "Streaming:      ", m.streaming)
    println(io, "Executor:       ", executor(m))
    println(io, "Compile:        ", compile(m))
    return println(io, "Seed:           ", seed(m))
end
