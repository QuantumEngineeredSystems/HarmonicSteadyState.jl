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

_to_compile_mode(c::HC.CompileMode.T) = c
_to_compile_mode(c::Bool) = c ? HC.CompileMode.COMPILED : HC.CompileMode.INTERPRETED
function _to_compile_mode(c::Symbol)
    c === :none && return HC.CompileMode.INTERPRETED
    c === :mixed && return HC.CompileMode.COMPILED
    c === :all && return HC.CompileMode.COMPILED_ALL
    return throw(
        ArgumentError("Unknown compile mode :$c; expected :none, :mixed, or :all.")
    )
end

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
struct TotalDegree{T<:Complex} <: HomotopyContinuationMethod
    """Complex multiplying factor of the start system G(x) for the homotopy"""
    gamma::T
    """Boolean indicating if threading is enabled."""
    thread::Bool
    """Options for the tracker."""
    tracker_options::HomotopyContinuation.TrackerOptions
    """Options for the endgame."""
    endgame_options::HomotopyContinuation.EndgameOptions
    """Compilation options."""
    compile::HC.CompileMode.T
    """Seed for random number generation."""
    seed::UInt32

    function TotalDegree(;
        gamma::T=cis(2π * rand(Random.MersenneTwister(0xd8e5d8df))),
        thread::Bool=Threads.nthreads() > 1,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::Union{Bool,Symbol,HC.CompileMode.T}=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex}
        return new{T}(
            gamma, thread, tracker_options, endgame_options, _to_compile_mode(compile), seed
        )
    end
    function TotalDegree{T}(;
        gamma::Complex=cis(2π * rand(Random.MersenneTwister(0xd8e5d8df), T)),
        thread::Bool=Threads.nthreads() > 1,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::Union{Bool,Symbol,HC.CompileMode.T}=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex}
        return new{T}(
            gamma, thread, tracker_options, endgame_options, _to_compile_mode(compile), seed
        )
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
struct Polyhedral{T} <: HomotopyContinuationMethod
    """Boolean indicating if only non-zero solutions are considered."""
    only_non_zero::Bool
    """Transform cosine/sine quadrature pairs to complex coordinates `z = u + i v`,
    `w = u - i v` before constructing the polyhedral homotopy, reducing the mixed volume."""
    complex_coordinates::Bool
    """Boolean indicating if threading is enabled."""
    thread::Bool
    """Options for the tracker."""
    tracker_options::HomotopyContinuation.TrackerOptions
    """Options for the endgame."""
    endgame_options::HomotopyContinuation.EndgameOptions
    """Compilation options."""
    compile::HC.CompileMode.T
    """Seed for random number generation."""
    seed::UInt32

    function Polyhedral(;
        only_non_zero::Bool=false,
        complex_coordinates::Bool=true,
        thread::Bool=Threads.nthreads() > 1,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::Union{Bool,Symbol,HC.CompileMode.T}=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    )
        return new{ComplexF64}(
            only_non_zero,
            complex_coordinates,
            thread,
            tracker_options,
            endgame_options,
            _to_compile_mode(compile),
            seed,
        )
    end
    function Polyhedral{T}(;
        only_non_zero::Bool=false,
        complex_coordinates::Bool=true,
        thread::Bool=Threads.nthreads() > 1,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::Union{Bool,Symbol,HC.CompileMode.T}=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex}
        return new{T}(
            only_non_zero,
            complex_coordinates,
            thread,
            tracker_options,
            endgame_options,
            _to_compile_mode(compile),
            seed,
        )
    end
end

_normalize_group_actions(::Nothing) = ()
_normalize_group_actions(actions) = actions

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
struct Monodromy{T<:Complex,GA} <: HomotopyContinuationMethod
    """Optional seed solutions at `start_parameters`."""
    start_solutions::Vector{Vector{T}}
    """Optional base parameters for monodromy loops."""
    start_parameters::Vector{T}
    """Optional symmetry group generators (function or tuple of functions mapping a point to a point)."""
    group_actions::GA
    """When `group_actions` is provided, track one representative per equivalence class."""
    equivalence_classes::Bool
    """Optional known generic root count to stop monodromy early once reached."""
    target_solutions_count::Union{Nothing,Int}
    """Maximum number of monodromy loops without finding a new solution."""
    max_loops_no_progress::Int
    """Number of random damped-Newton attempts when auto-seeding (`start_solutions` empty)."""
    n_seed_attempts::Int
    """Boolean indicating if threading is enabled."""
    thread::Bool
    """Options for the tracker."""
    tracker_options::HomotopyContinuation.TrackerOptions
    """Options for the endgame."""
    endgame_options::HomotopyContinuation.EndgameOptions
    """Compilation options."""
    compile::HC.CompileMode.T
    """Seed for random number generation."""
    seed::UInt32

    function Monodromy(;
        start_solutions::Vector{<:AbstractVector}=Vector{ComplexF64}[],
        start_parameters::Vector=ComplexF64[],
        group_actions=(),
        equivalence_classes::Bool=true,
        target_solutions_count::Union{Nothing,Int}=nothing,
        max_loops_no_progress::Int=10,
        n_seed_attempts::Int=30,
        thread::Bool=Threads.nthreads() > 1,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::Union{Bool,Symbol,HC.CompileMode.T}=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    )
        sols = Vector{ComplexF64}[ComplexF64.(s) for s in start_solutions]
        pars = ComplexF64[ComplexF64(p) for p in start_parameters]
        ga = _normalize_group_actions(group_actions)
        return new{ComplexF64,typeof(ga)}(
            sols,
            pars,
            ga,
            equivalence_classes,
            target_solutions_count,
            max_loops_no_progress,
            n_seed_attempts,
            thread,
            tracker_options,
            endgame_options,
            _to_compile_mode(compile),
            seed,
        )
    end
end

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

When `streaming=true` (default), the coupling homotopy streams start points per thread
using `HomotopyContinuation.EndgameTracker` without materializing all Cartesian-product
start vectors or `PathResult` structs in memory.

# Fields
$(TYPEDFIELDS)
"""
struct DecoupledHomotopy{T<:Complex,GA} <: HomotopyContinuationMethod
    """Coupling parameters set to zero to decouple the system into independent blocks."""
    coupling_parameters::Vector{Num}
    """Method used to solve each decoupled block."""
    block_method::Union{TotalDegree{T},Polyhedral{T}}
    """Optional start parameters (in the order of `problem.parameters`)."""
    start_parameters::Vector{T}
    """Optional symmetry group generators (function or tuple of functions mapping a point to a point)."""
    group_actions::GA
    """Stream coupling homotopy tracks per thread to avoid materializing all start points and PathResults."""
    streaming::Bool
    """Boolean indicating if threading is enabled."""
    thread::Bool
    """Check if zero is a root."""
    check_zero::Bool
    """Options for the tracker."""
    tracker_options::HomotopyContinuation.TrackerOptions
    """Options for the endgame."""
    endgame_options::HomotopyContinuation.EndgameOptions
    """Compilation options."""
    compile::HC.CompileMode.T
    """Seed for random number generation."""
    seed::UInt32

    function DecoupledHomotopy(
        coupling_parameters::AbstractVector{<:Num};
        block_method::Union{TotalDegree,Polyhedral}=Polyhedral(),
        start_parameters::Vector=Vector{ComplexF64}(),
        group_actions=(),
        streaming::Bool=true,
        thread::Bool=Threads.nthreads() > 1,
        check_zero::Bool=true,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::Union{Bool,Symbol,HC.CompileMode.T}=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    )
        isempty(coupling_parameters) && throw(
            ArgumentError("`coupling_parameters` must contain at least one parameter.")
        )
        T = typeof(block_method).parameters[1]
        start_params =
            eltype(start_parameters) == T ? start_parameters : Vector{T}(start_parameters)
        ga = _normalize_group_actions(group_actions)
        return new{T,typeof(ga)}(
            Num[coupling_parameters...],
            block_method,
            start_params,
            ga,
            streaming,
            thread,
            check_zero,
            tracker_options,
            endgame_options,
            _to_compile_mode(compile),
            seed,
        )
    end
end

function DecoupledHomotopy(coupling_parameter::Num; kwargs...)
    return DecoupledHomotopy(Num[coupling_parameter]; kwargs...)
end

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
    T,WM<:Union{TotalDegree{T},Polyhedral{T},Monodromy{T},DecoupledHomotopy{T}}
} <: HomotopyContinuationMethod
    """Method used for the warmup system."""
    warm_up_method::WM
    """Start parameters."""
    start_parameters::Vector{T}
    """Boolean indicating if threading is enabled."""
    thread::Bool
    """Check if zero is a root"""
    check_zero::Bool
    """Options for the tracker."""
    tracker_options::HomotopyContinuation.TrackerOptions
    """Options for the endgame."""
    endgame_options::HomotopyContinuation.EndgameOptions
    """Compilation options."""
    compile::HC.CompileMode.T
    """Seed for random number generation."""
    seed::UInt32

    function WarmUp(;
        warm_up_method::Union{TotalDegree,Polyhedral,Monodromy,DecoupledHomotopy}=TotalDegree(),
        start_parameters::Vector=Vector{ComplexF64}(),
        thread::Bool=Threads.nthreads() > 1,
        check_zero::Bool=true,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::Union{Bool,Symbol,HC.CompileMode.T}=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    )
        T1 = eltype(start_parameters)
        T2 = typeof(warm_up_method).parameters[1]
        if T1 != T2
            @warn "The start parameters and the method parameters do not match.
            The start parameters are converted to the method parameters."
            start_parameters = Vector{T2}(start_parameters)
        end
        return new{T2,typeof(warm_up_method)}(
            warm_up_method,
            start_parameters,
            thread,
            check_zero,
            tracker_options,
            endgame_options,
            _to_compile_mode(compile),
            seed,
        )
    end
    function WarmUp{T}(;
        warm_up_method::Union{
            TotalDegree{T},Polyhedral{T},Monodromy{T},DecoupledHomotopy{T}
        }=Polyhedral{T}(),
        start_parameters::Vector=Vector{T}(),
        thread::Bool=Threads.nthreads() > 1,
        check_zero::Bool=true,
        tracker_options::HomotopyContinuation.TrackerOptions=HomotopyContinuation.TrackerOptions(),
        endgame_options::HomotopyContinuation.EndgameOptions=HomotopyContinuation.EndgameOptions(),
        compile::Union{Bool,Symbol,HC.CompileMode.T}=HC.CompileMode.INTERPRETED,
        seed::UInt32=0xd8e5d8df,
    ) where {T<:Complex}
        return new{T,typeof(warm_up_method)}(
            warm_up_method,
            start_parameters,
            thread,
            check_zero,
            tracker_options,
            endgame_options,
            _to_compile_mode(compile),
            seed,
        )
    end
end

"""
    thread(method::SteadyStateMethod) -> Bool

Returns whether threading is enabled for the given method. The number of available threads
is controlled by the environment variable `JULIA_NUM_THREADS`.
"""
thread(method::HomotopyContinuationMethod) = method.thread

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
    compile(method::SteadyStateMethod) -> Union{Bool,Symbol}

Returns the compile options for the given method. If `true` then a system is compiled to a
straight line program for evaluation. This induces a compilation overhead. If `false` then
the generated program is only interpreted. This is slower than the compiled version,
but does not introduce compilation overhead.
"""
compile(method::HomotopyContinuationMethod) = method.compile

"""
    seed(method::SteadyStateMethod) -> UInt32

Returns the seed for random number generation for the given method.
"""
seed(method::HomotopyContinuationMethod) = method.seed

function _hc_executor(method::HomotopyContinuationMethod)
    return thread(method) ? HC.ThreadedExecutor() : HC.SerialExecutor()
end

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
    return (executor=_hc_executor(method), seed=seed(method))
end

"""
    alg_specific_options(method::TotalDegree) -> NamedTuple

Returns a named tuple of specific algorithm options for the Total Degree method.
"""
alg_specific_options(method::TotalDegree) = (gamma=method.gamma,)

"""
    alg_specific_options(method::Polyhedral) -> NamedTuple

Returns a named tuple of specific algorithm options for the Polyhedral method.
"""
alg_specific_options(method::Polyhedral) = (only_non_zero=method.only_non_zero,)

"""
    method_symbol(m::Polyhedral) -> Symbol

Returns the symbol for the Polyhedral method identified by HomotopyContinuation/jl.
"""
method_symbol(m::Polyhedral) = :polyhedral

"""
    method_symbol(m::TotalDegree) -> Symbol

Returns the symbol for the Total Degree method identified by HomotopyContinuation.jl.
"""
method_symbol(m::TotalDegree) = :total_degree

"""
    Base.show(io::IO, m::WarmUp)

Displays information about the Warm Up method.
"""
function Base.show(io::IO, m::WarmUp)
    println(io, "$(typeof(m)) method:")
    println(io, "Threading:         ", thread(m))
    println(io, "Compile:           ", compile(m))
    return println(io, "Seed:              ", seed(m))
end

"""
    Base.show(io::IO, m::TotalDegree)

Displays information about the Total Degree method.
"""
function Base.show(io::IO, m::TotalDegree)
    println(io, "$(typeof(m)) method:")
    println(io, "Gamma:     ", m.gamma)
    println(io, "Threading: ", thread(m))
    println(io, "Compile:   ", compile(m))
    return println(io, "Seed:      ", seed(m))
end

"""
    Base.show(io::IO, m::Polyhedral)

Displays information about the Polyhedral method.
"""
function Base.show(io::IO, m::Polyhedral)
    println(io, "$(typeof(m)) method:")
    println(io, "Zero solutions: ", !m.only_non_zero)
    println(io, "Complex coords: ", m.complex_coordinates)
    println(io, "Threading:      ", thread(m))
    println(io, "Compile:        ", compile(m))
    return println(io, "Seed:           ", seed(m))
end

"""
    Base.show(io::IO, m::Monodromy)

Displays information about the Monodromy method.
"""
function Base.show(io::IO, m::Monodromy)
    println(io, "$(typeof(m)) method:")
    println(io, "Target count:   ", something(m.target_solutions_count, "auto"))
    println(io, "Max no-prog:    ", m.max_loops_no_progress)
    println(io, "Group actions:  ", m.group_actions !== ())
    println(io, "Threading:      ", thread(m))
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
    println(io, "Threading:      ", thread(m))
    println(io, "Compile:        ", compile(m))
    return println(io, "Seed:           ", seed(m))
end
