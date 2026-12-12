"""
Continuation of user-chosen steady states along a 1D parameter path, with fold and
stability-index event detection, Morse index, and Poincare-Hopf topological index checks.
"""

"""
$(TYPEDEF)

A bifurcation event detected while following a steady state along a parameter path.

# Fields
$(TYPEDFIELDS)
"""
struct BifurcationEvent{P}
    "Event kind: `:fold`, `:hopf`, or `:index_change`."
    kind::Symbol
    "Parameter value where the event occurred (refined by bisection)."
    at::P
    "State at (or just before) the event."
    state::Vector{ComplexF64}
    "Morse index before the event."
    index_before::Int
    "Morse index after the event (`-1` for a fold where the real branch ends)."
    index_after::Int
end

"""
$(TYPEDEF)

Continuation record for a single start state followed by [`follow_states`](@ref).

# Fields
$(TYPEDFIELDS)
"""
struct BranchFollow{P}
    "Primary fate along the path: `:continued`, `:fold`, or `:index_change`."
    fate::Symbol
    "Parameter value of the first event, or the final parameter if `:continued`."
    at::P
    "Morse index (number of unstable eigenvalues) at the start of the path."
    index::Int
    "States at every node reached along the path."
    states::Vector{Vector{ComplexF64}}
    "All bifurcation events detected along the path."
    events::Vector{BifurcationEvent{P}}
end

"""
$(TYPEDEF)

Output of [`follow_states`](@ref). Indexable by branch (`out[k]` returns a
[`BranchFollow`](@ref) with `.fate`, `.at`, `.index`, `.states`, `.events`), while
`out.result` is a standard `Result{1}` preserving branch identity (no branch reordering,
dead branches `NaN`-padded).

# Fields
$(TYPEDFIELDS)
"""
struct FollowResult{R<:Result,P}
    "1D `Result` containing the followed branches in start-state order."
    result::R
    "Per-branch continuation summaries and events."
    branches::Vector{BranchFollow{P}}
    "Matrix of Morse indices (`n_branches × n_nodes`), with `-1` for unreached/`NaN` entries."
    morse_indices::Matrix{Int}
    "Poincare-Hopf index sum `Σ (-1)^m` over surviving real states at each path node."
    poincare_hopf::Vector{Int}
end

Base.length(fr::FollowResult) = length(fr.branches)
Base.getindex(fr::FollowResult, i::Int) = fr.branches[i]
Base.firstindex(fr::FollowResult) = firstindex(fr.branches)
Base.lastindex(fr::FollowResult) = lastindex(fr.branches)
Base.eachindex(fr::FollowResult) = eachindex(fr.branches)
Base.keys(fr::FollowResult) = keys(fr.branches)
Base.iterate(fr::FollowResult, state...) = iterate(fr.branches, state...)

function Base.show(io::IO, fr::FollowResult)
    n_b, n_p = size(fr.morse_indices)
    n_cont = count(b -> b.fate == :continued, fr.branches)
    n_fold = count(b -> b.fate == :fold, fr.branches)
    n_idx = count(b -> b.fate == :index_change, fr.branches)
    return print(
        io,
        "FollowResult($n_b branches over $n_p nodes: ",
        "$n_cont continued, $n_fold fold, $n_idx index_change)",
    )
end

"""
    morse_index(J::AbstractMatrix; rel_tol=1e-10) -> Int

Number of eigenvalues of `J` with strictly positive real part (`real(λ) >= rel_tol * scale`),
i.e. the number of unstable directions of a steady state.
"""
function morse_index(J::AbstractMatrix; rel_tol::Real=1e-10)
    any(!isfinite, J) && return -1
    λs = eigvals(J)
    isempty(λs) && return 0
    scale = maximum(abs, λs)
    return count(λ -> real(λ) >= rel_tol * scale, λs)
end

function _morse_from_spectrum(spectrum, x::AbstractVector, p_val; rel_tol::Real=1e-10)
    λs = spectrum(vcat(ComplexF64.(x), ComplexF64(p_val)))
    isempty(λs) && return 0
    scale = maximum(abs, λs)
    return count(λ -> real(λ) >= rel_tol * scale, λs)
end

"""
    morse_index(res::Result; rel_tol=1e-10)

Compute the Morse index (number of unstable eigenvalues of [`stability_spectrum`](@ref))
for every physical solution in `res`. Non-physical solutions receive `-1`.
"""
function morse_index(res::Result; rel_tol::Real=1e-10)
    spectrum = stability_spectrum(res)
    phys = get(res.classes, "physical", nothing)
    pars = collect(values(res.swept_parameters))
    n_pars = length(pars)
    out = [fill(-1, branch_count(res)) for _ in CartesianIndices(res.solutions)]
    for idx in CartesianIndices(res.solutions)
        p_vals = ComplexF64[ComplexF64(pars[i][idx[i]]) for i in 1:n_pars]
        for b in 1:branch_count(res)
            sol = res.solutions[idx][b]
            is_p = isnothing(phys) ? _is_physical(sol) : phys[idx][b]
            is_p || continue
            λs = spectrum(vcat(ComplexF64.(sol), p_vals))
            isempty(λs) && continue
            scale = maximum(abs, λs)
            out[idx][b] = count(λ -> real(λ) >= rel_tol * scale, λs)
        end
    end
    return out
end

"""
    poincare_hopf_index(res::Result; rel_tol=1e-10)

Compute the Poincare-Hopf index sum ``\\sum (-1)^{m_k}`` over all physical steady states at
each parameter point in `res`, where ``m_k`` is the Morse index of the algebraic Jacobian
`res.jacobian`.

For a dissipative system whose flow points inward at large amplitude, the sum equals `1` if
all hyperbolic steady states are present. Note that this is a parity diagnostic, not a
completeness proof: a missing saddle-node pair contributes `(+1) + (-1) = 0`.
"""
function poincare_hopf_index(res::Result; rel_tol::Real=1e-10)
    phys = get(res.classes, "physical", nothing)
    pars = collect(values(res.swept_parameters))
    n_pars = length(pars)
    out = zeros(Int, size(res.solutions))
    for idx in CartesianIndices(res.solutions)
        p_vals = ComplexF64[ComplexF64(pars[i][idx[i]]) for i in 1:n_pars]
        s = 0
        for b in 1:branch_count(res)
            sol = res.solutions[idx][b]
            is_p = isnothing(phys) ? _is_physical(sol) : phys[idx][b]
            is_p || continue
            m = morse_index(res.jacobian(vcat(ComplexF64.(sol), p_vals)); rel_tol)
            m >= 0 && (s += iseven(m) ? 1 : -1)
        end
        out[idx] = s
    end
    return out
end

function _normalize_start_states(start, var_syms::Vector{Num})
    if start isa Result
        length(start.solutions) == 1 || throw(
            ArgumentError(
                "Passing a Result as `start` requires a single-point Result; " *
                "pass `res[idx]` or a vector of states instead.",
            ),
        )
        phys = get(start.classes, "physical", nothing)
        sols = start.solutions[1]
        return Vector{ComplexF64}[
            ComplexF64.(sols[b]) for
            b in eachindex(sols) if (isnothing(phys) ? _is_physical(sols[b]) : phys[1][b])
        ]
    elseif start isa AbstractVector{<:AbstractDict}
        return Vector{ComplexF64}[
            ComplexF64[ComplexF64(d[v]) for v in var_syms] for d in start
        ]
    else
        return Vector{ComplexF64}[ComplexF64.(x) for x in start]
    end
end

function _hc_track_step(
    sys::HC.System, x::Vector{ComplexF64}, p0::Vector{ComplexF64}, p1::Vector{ComplexF64}
)
    res = HC.solve(
        sys,
        [x];
        start_parameters=p0,
        target_parameters=p1,
        show_progress=false,
        threading=false,
    )
    sols = HC.solutions(res)
    return isempty(sols) ? nothing : sols[1]
end

function _is_real_state(x::AbstractVector, imag_tol::Real)
    return all(isfinite, x) &&
           maximum(abs, imag.(x)) <= imag_tol * max(1.0, sqrt(sum(abs2, x)))
end

function _bisect_fold(
    sys::HC.System,
    x_lo::Vector{ComplexF64},
    v_lo::Float64,
    v_hi::Float64,
    pv,
    imag_tol::Float64,
    iters::Int,
)
    a, b = v_lo, v_hi
    xa = x_lo
    for _ in 1:iters
        mid = 0.5 * (a + b)
        xm = _hc_track_step(sys, xa, pv(a), pv(mid))
        if isnothing(xm) || !_is_real_state(xm, imag_tol)
            b = mid
        else
            a = mid
            xa = xm
        end
    end
    return 0.5 * (a + b), xa
end

function _bisect_index_change(
    sys::HC.System,
    spectrum,
    x_lo::Vector{ComplexF64},
    v_lo::Float64,
    v_hi::Float64,
    m_lo::Int,
    pv,
    imag_tol::Float64,
    rel_tol::Float64,
    iters::Int,
)
    a, b = v_lo, v_hi
    xa = x_lo
    for _ in 1:iters
        mid = 0.5 * (a + b)
        xm = _hc_track_step(sys, xa, pv(a), pv(mid))
        if isnothing(xm) || !_is_real_state(xm, imag_tol)
            b = mid
            continue
        end
        mm = _morse_from_spectrum(spectrum, xm, mid; rel_tol)
        if mm == m_lo
            a = mid
            xa = xm
        else
            b = mid
        end
    end
    return 0.5 * (a + b), xa
end

"""
    follow_states(eom::HarmonicEquation, start, swept::Pair, fixed::AbstractDict; kwargs...) -> FollowResult

Follow a chosen set of steady states `start` along a 1D parameter path `swept = par => values`,
with all remaining parameters in `fixed`. Only the given states are tracked (cost is
independent of the Bezout bound).

`start` may be a vector of state vectors (in the variable order of `eom`), a vector of
`OrderedDict`s (such as `res0[1]`), or a single-point `Result` (whose physical states are
used).

Returns a [`FollowResult`](@ref) whose `out[k]` entry gives `fate` (`:continued`, `:fold`,
or `:index_change`), `at` (bisection-refined event parameter value), `index` (initial Morse
index), `states`, and `events`, while `out.result` is a `Result{1}` with branch identity
preserved.

# Keyword arguments
- `imag_tol=IM_TOL`: relative imaginary tolerance for detecting when a real state turns complex at a fold.
- `rel_tol=1e-10`: relative real-part tolerance for computing the Morse index.
- `start_tol=1e-6`: relative residual tolerance for verifying start states at `values[1]`.
- `bisect_iters=12`: bisection iterations used to refine fold and index-change locations (`0` disables bisection).
- `stop_on_index_change=false`: if `true`, stop tracking a branch at its first stability-index change.
- `jacobian_backend=nothing`: passed to `HomotopyContinuationProblem`.
"""
function follow_states(
    eom::HarmonicEquation,
    start,
    swept::Pair,
    fixed::AbstractDict;
    imag_tol::Real=IM_TOL,
    rel_tol::Real=1e-10,
    start_tol::Real=1e-6,
    bisect_iters::Int=12,
    stop_on_index_change::Bool=false,
    jacobian_backend=nothing,
)
    par, raw_vals = first(swept), collect(last(swept))
    vals = Float64.(raw_vals)
    n_nodes = length(vals)
    n_nodes >= 2 ||
        throw(ArgumentError("`swept` path must contain at least 2 parameter values."))

    swept_dict = OrderedDict(par => vals)
    fixed_dict = OrderedDict(fixed)
    prob = HomotopyContinuationProblem(eom, swept_dict, fixed_dict; jacobian_backend)
    declare_variables(prob)
    sys = prob.system

    start_vecs = _normalize_start_states(start, prob.variables)
    n_branches = length(start_vecs)
    n_vars = length(prob.variables)

    pv(v) = ComplexF64[
        isequal(p, par) ? ComplexF64(v) : ComplexF64(fixed_dict[p]) for p in prob.parameters
    ]

    # Build a temporary 1-node Result just to obtain the exact stability_spectrum (1st or 2nd order)
    dummy_sols = [
        [fill(ComplexF64(NaN), n_vars) for _ in 1:max(n_branches, 1)] for _ in 1:n_nodes
    ]
    unique_fixed, _ = _prepare_input_params(
        prob, prob.swept_parameters, prob.fixed_parameters
    )
    res = Result(
        dummy_sols,
        prob.swept_parameters,
        unique_fixed,
        prob,
        Dict{String,Array{BitVector,1}}(),
        zeros(Int64, n_nodes),
        prob.jacobian,
        UInt32(0),
    )
    spectrum = stability_spectrum(res)

    branches = Vector{BranchFollow{Float64}}(undef, n_branches)
    morse_mat = fill(-1, n_branches, n_nodes)
    alg_morse_mat = fill(-1, n_branches, n_nodes)

    for b in 1:n_branches
        x = copy(start_vecs[b])
        p1 = pv(vals[1])
        res_norm = sqrt(sum(abs2, sys(x, p1)))
        res_norm <= start_tol * max(1.0, sqrt(sum(abs2, x))) || throw(
            ArgumentError(
                "Start state $b does not solve the system at $(par) = $(vals[1]) (residual = $res_norm).",
            ),
        )

        m0 = _morse_from_spectrum(spectrum, x, vals[1]; rel_tol)
        m_prev = m0
        morse_mat[b, 1] = m0
        alg_morse_mat[b, 1] = morse_index(
            prob.jacobian(vcat(x, ComplexF64(vals[1]))); rel_tol
        )
        res.solutions[1][b] = x

        states = Vector{ComplexF64}[x]
        events = BifurcationEvent{Float64}[]
        fate = :continued
        at = vals[end]

        for i in 2:n_nodes
            x_next = _hc_track_step(sys, x, pv(vals[i - 1]), pv(vals[i]))
            if isnothing(x_next) || !_is_real_state(x_next, imag_tol)
                at_fold, x_fold = if bisect_iters > 0
                    _bisect_fold(
                        sys,
                        x,
                        vals[i - 1],
                        vals[i],
                        pv,
                        Float64(imag_tol),
                        bisect_iters,
                    )
                else
                    (vals[i], x)
                end
                push!(events, BifurcationEvent(:fold, at_fold, x_fold, m_prev, -1))
                if fate == :continued
                    fate = :fold
                    at = at_fold
                end
                break
            end

            x = x_next
            push!(states, x)
            res.solutions[i][b] = x
            m_cur = _morse_from_spectrum(spectrum, x, vals[i]; rel_tol)
            morse_mat[b, i] = m_cur
            alg_morse_mat[b, i] = morse_index(
                prob.jacobian(vcat(x, ComplexF64(vals[i]))); rel_tol
            )

            if m_cur != m_prev
                at_ev, x_ev = if bisect_iters > 0
                    _bisect_index_change(
                        sys,
                        spectrum,
                        states[end - 1],
                        vals[i - 1],
                        vals[i],
                        m_prev,
                        pv,
                        Float64(imag_tol),
                        Float64(rel_tol),
                        bisect_iters,
                    )
                else
                    (vals[i], x)
                end
                ev_kind = abs(m_cur - m_prev) == 2 ? :hopf : :index_change
                push!(events, BifurcationEvent(ev_kind, at_ev, x_ev, m_prev, m_cur))
                if fate == :continued
                    fate = :index_change
                    at = at_ev
                end
                m_prev = m_cur
                stop_on_index_change && break
            end
        end

        branches[b] = BranchFollow(fate, at, m0, states, events)
    end

    # Classify the embedded Result without reordering branches (preserves branch identity)
    if n_branches > 0
        classify_solutions!(res, _is_physical, "physical")
        classify_solutions!(res, _is_stable(res), "stable")
        classify_solutions!(res, _is_Hopf_unstable(res), "Hopf")
        classify_binaries!(res)
    end

    ph = Int[
        sum(
            (iseven(alg_morse_mat[b, i]) ? 1 : -1) for
            b in 1:n_branches if alg_morse_mat[b, i] >= 0;
            init=0,
        ) for i in 1:n_nodes
    ]

    return FollowResult(res, branches, morse_mat, ph)
end
