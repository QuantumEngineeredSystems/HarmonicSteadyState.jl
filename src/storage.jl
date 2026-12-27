"""
    AbstractStoragePolicy

Abstract supertype for solution storage policies passed to [`WarmUp`](@ref).
Concrete policies: [`AllSolutions`](@ref) and [`PhysicalOnly`](@ref).
"""
abstract type AbstractStoragePolicy end

"""
    AllSolutions(; max_bytes = 2 * 1024^3)

Retain all tracked complex solutions (default for [`WarmUp`](@ref), preserving full
complex branch compatibility). `max_bytes` guards against accidental dense-array OOM
when `n_points * n_paths * n_vars * 16` exceeds the limit.
"""
struct AllSolutions <: AbstractStoragePolicy
    max_bytes::Int
end
function AllSolutions(; max_bytes::Int=2 * 1024^3)
    max_bytes > 0 || throw(ArgumentError("`max_bytes` must be positive."))
    return AllSolutions(max_bytes)
end

"""
    PhysicalOnly(; verify = true)

Stream homotopy endpoints through `HomotopyContinuation.foreach_path_view`, retaining only
real physical steady states in compact [`PhysicalPointSolutions`](@ref) columns (`Float64`,
zero `NaN` padding). When `verify = true`, runs `CompactDigest` collision auditing and
Krawczyk/Newton reality verification.
"""
struct PhysicalOnly <: AbstractStoragePolicy
    verify::Bool
end
PhysicalOnly(; verify::Bool=true) = PhysicalOnly(verify)

"""
    CompletenessLevel

Scoped enum indicating the epistemic completeness status recorded in a
[`CompletenessCertificate`](@ref):
- `CompletenessLevel.CERTIFIED_CAP`: unconditional computer-assisted proof via
  outward-rounded interval arithmetic and weighted rotated LMI contraction.
- `CompletenessLevel.PROVEN_HOMOTOPY`: complete algebraic homotopy tracking with zero
  failed paths and zero unresolved collisions.
- `CompletenessLevel.INCOMPLETE`: solver hit a certified complexity ceiling, unverified
  boxes, failed paths, or unresolved collisions.
- `CompletenessLevel.HEURISTIC`: non-exhaustive method (for example, [`Monodromy`](@ref)
  without a proven root count).
"""
module CompletenessLevel
@enum T::UInt8 begin
    CERTIFIED_CAP = 0
    PROVEN_HOMOTOPY = 1
    INCOMPLETE = 2
    HEURISTIC = 3
end
end

"""
    CompletenessCertificate

Machine-readable audit record attached to every [`Result`](@ref), summarizing the solver
method, tracking/box counts, and epistemic completeness status. Check with
[`is_complete`](@ref) and inspect with [`certificate`](@ref).

# Fields
$(TYPEDFIELDS)
"""
struct CompletenessCertificate
    """Epistemic completeness level."""
    level::CompletenessLevel.T
    """Diagnostic label describing the solver path executed (never dispatched on)."""
    method::String
    """Total homotopy paths tracked (0 for non-homotopy solvers)."""
    paths_tracked::Int64
    """Unique finite solutions recovered (or certified real roots for Solver 2)."""
    unique_finite::Int64
    """Paths classified as diverging to infinity."""
    at_infinity::Int64
    """Number of failed homotopy paths."""
    failed::Int64
    """Number of unresolved path collisions after extended-precision verification."""
    unresolved_collisions::Int64
    """Number of unverified interval boxes remaining at termination."""
    boxes_unverified::Int64
    """Certified LMI contraction margin `mu_cert` for Solver 2, or `NaN` for Solver 1."""
    margin::Float64
end

function CompletenessCertificate(;
    level::CompletenessLevel.T=CompletenessLevel.PROVEN_HOMOTOPY,
    method::String="homotopy",
    paths_tracked::Integer=0,
    unique_finite::Integer=0,
    at_infinity::Integer=0,
    failed::Integer=0,
    unresolved_collisions::Integer=0,
    boxes_unverified::Integer=0,
    margin::Real=NaN,
)
    return CompletenessCertificate(
        level,
        method,
        Int64(paths_tracked),
        Int64(unique_finite),
        Int64(at_infinity),
        Int64(failed),
        Int64(unresolved_collisions),
        Int64(boxes_unverified),
        Float64(margin),
    )
end

function _default_certificate()::CompletenessCertificate
    return CompletenessCertificate(;
        level=CompletenessLevel.PROVEN_HOMOTOPY, method="homotopy"
    )
end

"""
    is_complete(c::CompletenessCertificate) -> Bool
    is_complete(res::Result) -> Bool

Return `true` if `c` (or `certificate(res)`) records a proven complete solve
(`CERTIFIED_CAP` or `PROVEN_HOMOTOPY`) with zero failed paths, zero unresolved collisions,
and zero unverified boxes.
"""
function is_complete(c::CompletenessCertificate)::Bool
    ok_level =
        c.level == CompletenessLevel.CERTIFIED_CAP ||
        c.level == CompletenessLevel.PROVEN_HOMOTOPY
    return ok_level &&
           c.failed == 0 &&
           c.unresolved_collisions == 0 &&
           c.boxes_unverified == 0
end

function Base.show(io::IO, c::CompletenessCertificate)
    print(
        io,
        "CompletenessCertificate(",
        c.level,
        ", method=",
        repr(c.method),
        ", complete=",
        is_complete(c),
    )
    if c.paths_tracked > 0
        print(
            io,
            ", paths=",
            c.paths_tracked,
            ", finite=",
            c.unique_finite,
            ", inf=",
            c.at_infinity,
            ", failed=",
            c.failed,
            ", collisions=",
            c.unresolved_collisions,
        )
    else
        print(io, ", unique=", c.unique_finite, ", unverified=", c.boxes_unverified)
        isfinite(c.margin) && print(io, ", margin=", round(c.margin; sigdigits=4))
    end
    return print(io, ")")
end

const _ColView = SubArray{
    Float64,1,Matrix{Float64},Tuple{Base.Slice{Base.OneTo{Int}},Int},true
}

"""
    PhysicalPointSolutions

Compact column-major real solution store for a single parameter grid point.
Each column of `data` is one real steady state of length `nvars`, with zero `NaN` padding.
Persistent branch identifiers are stored in sorted `branch_ids` (empty means `1:size(data, 2)`),
and optional symmetry orbit multiplicities in `orbit_sizes` (empty means all `1`).
"""
struct PhysicalPointSolutions <: AbstractVector{_ColView}
    data::Matrix{Float64}
    branch_ids::Vector{Int}
    orbit_sizes::Vector{Int}
end

function PhysicalPointSolutions(nvars::Int)
    return PhysicalPointSolutions(Matrix{Float64}(undef, nvars, 0), Int[], Int[])
end

function PhysicalPointSolutions(
    cols::Vector{Vector{Float64}},
    nvars::Int;
    branch_ids::Vector{Int}=Int[],
    orbit_sizes::Vector{Int}=Int[],
)
    k = length(cols)
    mat = Matrix{Float64}(undef, nvars, k)
    @inbounds for j in 1:k
        c = cols[j]
        for i in 1:nvars
            mat[i, j] = c[i]
        end
    end
    return PhysicalPointSolutions(mat, branch_ids, orbit_sizes)
end

Base.size(ps::PhysicalPointSolutions) = (size(ps.data, 2),)
Base.IndexStyle(::Type{PhysicalPointSolutions}) = IndexLinear()
@inline function Base.getindex(ps::PhysicalPointSolutions, i::Int)::_ColView
    return @view ps.data[:, i]
end

solution_type(::AbstractArray{PhysicalPointSolutions}) = Float64

@inline function _branch_slot(ps::PhysicalPointSolutions, branch::Int)::Int
    if isempty(ps.branch_ids)
        return (1 <= branch <= size(ps.data, 2)) ? branch : 0
    end
    idx = searchsortedfirst(ps.branch_ids, branch)
    if idx <= length(ps.branch_ids) && @inbounds(ps.branch_ids[idx]) == branch
        return idx
    end
    return 0
end

@inline function _branch_slot(v::AbstractVector, branch::Int)::Int
    return (1 <= branch <= length(v)) ? branch : 0
end

@inline function _branch_id_at_slot(ps::PhysicalPointSolutions, slot::Int)::Int
    return isempty(ps.branch_ids) ? slot : @inbounds(ps.branch_ids[slot])
end

@inline function _orbit_size_at_slot(ps::PhysicalPointSolutions, slot::Int)::Int
    return isempty(ps.orbit_sizes) ? 1 : @inbounds(ps.orbit_sizes[slot])
end

@inline function _max_branch_id(ps::PhysicalPointSolutions)::Int
    isempty(ps.branch_ids) && return size(ps.data, 2)
    return @inbounds ps.branch_ids[end]
end

function _branch_ids(ps::PhysicalPointSolutions)
    return isempty(ps.branch_ids) ? (1:size(ps.data, 2)) : ps.branch_ids
end

function _reorder_physical_point(ps::PhysicalPointSolutions, perm::Vector{Int})
    new_data = ps.data[:, perm]
    new_bids = isempty(ps.branch_ids) ? Int[] : ps.branch_ids[perm]
    new_orbits = isempty(ps.orbit_sizes) ? Int[] : ps.orbit_sizes[perm]
    return PhysicalPointSolutions(new_data, new_bids, new_orbits)
end
