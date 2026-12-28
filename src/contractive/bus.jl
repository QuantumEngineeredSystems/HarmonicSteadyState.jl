# Cavity-Bus & Hybrid Sparse-Lattice+Bus Eliminators for Solver 2 (`ContractiveReduction`).
# Zero external dependencies; strictly concrete structs behind `_AbstractFiberEliminator`.

abstract type _AbstractFiberEliminator end

# ---------------------------------------------------------------------------
# 1. Automatic Rank-r Collective Cavity-Bus Detection & Lifting
#    Turns dense L = L_sparse + U_bus * V_bus^T into a sparse network + 1 synthetic
#    LINEAR hub site S = V_bus^T x, unlocking both Hybrid Sparse+Bus (MonotoneBath)
#    and Block-Diagonal Cavity-Bus Stars (DecoupledFiberEliminator)!
# ---------------------------------------------------------------------------

struct _BusLiftResult
    lifted_net::_ContractiveNetwork
    orig_nvars::Int
    hub_site::Int
    bus_dim::Int
end

function _detect_and_lift_cavity_bus(
    net::_ContractiveNetwork
)::Union{Nothing,_BusLiftResult}
    N = net.n_sites
    N >= 5 || return nothing
    # All sites must be 2D for uniform rank-1/2 quadrature bus detection
    all(d -> d == 2, net.site_dim) || return nothing
    # Only run when off-diagonal coupling is relatively dense (avg degree >= 4)
    total_off = sum(length, net.off_blocks)
    total_off >= 4 * N || return nothing

    # Build lookup map for existing off-diagonal 2x2 blocks
    off_map = [
        Dict{Int,Matrix{Float64}}(s2 => M for (s2, M) in net.off_blocks[s]) for s in 1:N
    ]

    # Strategy A: Uniform / Mean-Field Collective Bus L = L_sparse + J_bus * (1*1^T - I)
    # Find the median off-diagonal 2x2 block across all i != j pairs
    vals = [Float64[] for _ in 1:4]
    for i in 1:N, j in 1:N
        i == j && continue
        M = get(off_map[i], j, nothing)
        if isnothing(M)
            push!(vals[1], 0.0)
            push!(vals[2], 0.0)
            push!(vals[3], 0.0)
            push!(vals[4], 0.0)
        else
            push!(vals[1], M[1, 1])
            push!(vals[2], M[2, 1])
            push!(vals[3], M[1, 2])
            push!(vals[4], M[2, 2])
        end
    end
    for k in 1:4
        sort!(vals[k])
    end
    mid = cld(length(vals[1]), 2)
    J_med = Float64[vals[1][mid] vals[3][mid]; vals[2][mid] vals[4][mid]]

    if LinearAlgebra.norm(J_med) > 1e-11
        # Check how sparse L_off - J_med * (1*1^T - I) is!
        nnz_rem = 0
        for i in 1:N, j in 1:N
            i == j && continue
            M = get(off_map[i], j, nothing)
            diff_nrm = if isnothing(M)
                LinearAlgebra.norm(J_med)
            else
                LinearAlgebra.norm(M .- J_med)
            end
            diff_nrm > 1e-11 && (nnz_rem += 1)
        end
        if nnz_rem <= 4 * N && nnz_rem < total_off
            # Exact IEEE-754 power-of-2 mean-field lift:
            # S_bar = (1 / scale_N) * sum_{j=1}^N x_j in R^2, where scale_N = prevpow(2, N)
            # is an exact power of 2 so multiplication by scale_N and (1/scale_N) has zero rounding error!
            # Any entry with R_ij != 0 is preserved explicitly (never dropped).
            scale_N = Float64(prevpow(2, N))
            inv_scale = 1.0 / scale_N
            S_Jmed = scale_N .* J_med
            new_sites = Vector{_SiteSpec}(undef, N + 1)
            new_off = [Tuple{Int,Matrix{Float64}}[] for _ in 1:(N + 1)]
            new_adj = [Int[] for _ in 1:(N + 1)]
            for i in 1:N
                st = net.sites[i]
                L_self_new = st.L_self .- J_med
                new_sites[i] = _SiteSpec(
                    st.kind,
                    copy(st.var_indices),
                    st.β3,
                    st.η3,
                    st.β5,
                    st.β_quad,
                    st.α_cub,
                    st.cone_center,
                    st.cone_cos_min,
                    L_self_new,
                    copy(st.b_self),
                )
                for j in 1:N
                    i == j && continue
                    M = get(off_map[i], j, nothing)
                    R_ij = isnothing(M) ? (-J_med) : (M .- J_med)
                    if maximum(abs, R_ij) > 0.0
                        push!(new_off[i], (j, R_ij))
                        push!(new_adj[i], j)
                    end
                end
                # Coupling from mean-field hub S_bar to site i is +(scale_N * J_med)
                push!(new_off[i], (N + 1, copy(S_Jmed)))
                push!(new_adj[i], N + 1)
                # Coupling from site i to mean-field hub S_bar is -(1/scale_N) * I_2 (exact in IEEE-754)
                push!(new_off[N + 1], (i, Float64[-inv_scale 0.0; 0.0 -inv_scale]))
                push!(new_adj[N + 1], i)
            end
            nvars_new = net.nvars + 2
            new_sites[N + 1] = _SiteSpec(
                _SiteNLKind.LINEAR,
                Int[net.nvars + 1, net.nvars + 2],
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                Float64[1.0 0.0; 0.0 1.0],
                zeros(Float64, 2),
            )
            site_offset = vcat(net.site_offset, net.nvars)
            site_dim = vcat(net.site_dim, 2)
            flat_to_prob = vcat(net.flat_to_prob, net.nvars + 1, net.nvars + 2)
            prob_to_flat = vcat(net.prob_to_flat, net.nvars + 1, net.nvars + 2)
            lifted = _ContractiveNetwork(
                nvars_new,
                N + 1,
                new_sites,
                new_off,
                new_adj,
                site_offset,
                site_dim,
                flat_to_prob,
                prob_to_flat,
            )
            return _BusLiftResult(lifted, net.nvars, N + 1, 2)
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------
# 2. Block-Diagonal Cavity-Bus Star (`_DecoupledFiberEliminator`)
#    Handles N = 20..100+ oscillators coupled ONLY through a 2D linear hub/bus
#    EVEN WHEN multiple nonlinear oscillators are simultaneously bistable!
# ---------------------------------------------------------------------------

struct _DuffingSiteParams
    site_idx::Int
    δ::Float64           # detuning in canonical form (δ + β r) x + γ J x = d
    γ::Float64           # damping
    β::Float64           # Kerr coefficient
    sign_J::Float64      # +1 if L_self = [δ -γ; γ δ], -1 if [δ γ; -γ δ]
    b::NTuple{2,Float64}
    L_to_hub::Matrix{Float64}   # 2x2 coupling block from hub S into site equation
    L_from_site::Matrix{Float64} # 2x2 coupling block from site into hub equation
    is_bistable::Bool
    r_turn_lo_iv::Iv     # outward-rounded enclosure of lower turning point r_lo
    r_turn_hi_iv::Iv     # outward-rounded enclosure of upper turning point r_hi
    y_turn_lo_iv::Iv     # outward-rounded enclosure of h(r_hi) (local min y)
    y_turn_hi_iv::Iv     # outward-rounded enclosure of h(r_lo) (local max y)
end

struct _DecoupledFiberEliminator <: _AbstractFiberEliminator
    net::_ContractiveNetwork
    hub_site::Int
    L_hub::Matrix{Float64}
    b_hub::Vector{Float64}
    sites::Vector{_DuffingSiteParams}
    R_hub::Float64
    orig_nvars::Int
end

function _extract_isotropic_duffing(st::_SiteSpec)
    (st.kind == _SiteNLKind.CUBIC_VDP && abs(st.η3) <= 1e-14 && abs(st.β3) > 1e-14) ||
        return nothing
    L = st.L_self
    # Require exact isotropic Duffing linear block (fp noise only): L[1,1] == L[2,2] and L[1,2] == -L[2,1]
    abs(L[1, 1] - L[2, 2]) <= 1e-14 * max(1.0, abs(L[1, 1])) || return nothing
    abs(L[1, 2] + L[2, 1]) <= 1e-14 * max(1.0, abs(L[1, 2])) || return nothing
    δ = 0.5 * (L[1, 1] + L[2, 2])
    g_raw = 0.5 * (L[2, 1] - L[1, 2]) # L = [δ -g_raw; g_raw δ]
    γ = abs(g_raw)
    γ > 1e-12 || return nothing
    sign_J = g_raw >= 0.0 ? 1.0 : -1.0
    β = st.β3
    # Turning points of h(r) = r * ((δ + β r)^2 + γ^2) in outward-rounded interval arithmetic:
    # h'(r) = 3 β^2 r^2 + 4 δ β r + (δ^2 + γ^2) = 0, disc = δ^2 - 3 γ^2
    δ_iv = Iv(δ)
    γ_iv = Iv(γ)
    β_iv = Iv(β)
    disc_iv = _iv_sqr(δ_iv) - 3.0 * _iv_sqr(γ_iv)
    # Classify as monostable ONLY when rigorously proven disc <= 0 or δ*β >= 0
    if disc_iv.hi <= 0.0 || δ * β >= 0.0
        return (δ, γ, β, sign_J, false, Iv(0.0), Iv(0.0), Iv(0.0), Iv(0.0))
    end
    sd_iv = _iv_sqrt_nonneg(Iv(max(0.0, disc_iv.lo), disc_iv.hi))
    denom_iv = 3.0 * _iv_sqr(β_iv)
    neg2db = -2.0 * (δ_iv * β_iv)
    absb_sd = Iv(abs(β)) * sd_iv
    r_lo_raw = (neg2db - absb_sd) / denom_iv
    r_hi_raw = (neg2db + absb_sd) / denom_iv
    r_lo_iv = Iv(max(0.0, r_lo_raw.lo), max(0.0, r_lo_raw.hi))
    r_hi_iv = Iv(max(r_lo_iv.lo, r_hi_raw.lo), max(r_lo_iv.hi, r_hi_raw.hi))
    y_hi_iv = _h_duff_iv(r_lo_iv, δ, γ, β)
    y_lo_iv = _h_duff_iv(r_hi_iv, δ, γ, β)
    return (δ, γ, β, sign_J, true, r_lo_iv, r_hi_iv, y_lo_iv, y_hi_iv)
end

function _try_build_decoupled_fiber_eliminator(
    net::_ContractiveNetwork, orig_nvars::Int
)::Union{Nothing,_DecoupledFiberEliminator}
    # Look for a single 2D LINEAR hub site where ALL other sites couple ONLY to this hub!
    hub = 0
    for s in 1:net.n_sites
        if net.sites[s].kind == _SiteNLKind.LINEAR && net.site_dim[s] == 2
            hub != 0 && return nothing
            hub = s
        end
    end
    hub == 0 && return nothing
    net.n_sites >= 3 || return nothing

    # Verify every non-hub site couples ONLY to hub and is isotropic cubic Duffing
    hub_map = Dict{Int,Matrix{Float64}}(s2 => M for (s2, M) in net.off_blocks[hub])
    duff_sites = _DuffingSiteParams[]
    for s in 1:net.n_sites
        s == hub && continue
        net.site_dim[s] == 2 || return nothing
        L_to_hub = zeros(Float64, 2, 2)
        for (s2, M) in net.off_blocks[s]
            s2 == hub || return nothing # must be 100% block-diagonal given hub!
            L_to_hub .+= M
        end
        L_from_site = get(hub_map, s, zeros(Float64, 2, 2))
        st = net.sites[s]
        info = _extract_isotropic_duffing(st)
        isnothing(info) && return nothing
        δ, γ, β, sign_J, is_bi, r_lo, r_hi, y_lo, y_hi = info
        push!(
            duff_sites,
            _DuffingSiteParams(
                s,
                δ,
                γ,
                β,
                sign_J,
                (st.b_self[1], st.b_self[2]),
                L_to_hub,
                L_from_site,
                is_bi,
                r_lo,
                r_hi,
                y_lo,
                y_hi,
            ),
        )
    end

    R_box, ok_box = _compute_apriori_box(net)
    ok_box || return nothing
    R_hub = R_box[hub]
    st_hub = net.sites[hub]
    return _DecoupledFiberEliminator(
        net, hub, copy(st_hub.L_self), copy(st_hub.b_self), duff_sites, R_hub, orig_nvars
    )
end

# Compute rigorous tagged interval branches (branch_id::UInt8, x_iv::NTuple{2,Iv}, dx_dS::NTuple{4,Iv})
# for one isotropic Duffing site given cavity box S_box = [S1, S2].
# branch_id: 0x01 = monostable / lower increasing, 0x02 = middle decreasing, 0x03 = upper increasing.
# Returns (branches, hit_fold::Bool).
function _site_fiber_branches(
    sp::_DuffingSiteParams, S_box::Vector{Iv}
)::Tuple{Vector{Tuple{UInt8,NTuple{2,Iv},NTuple{4,Iv}}},Bool}
    # Effective drive d = b - L_to_hub * S
    L = sp.L_to_hub
    d1 = Iv(sp.b[1]) - (L[1, 1] * S_box[1] + L[1, 2] * S_box[2])
    d2 = Iv(sp.b[2]) - (L[2, 1] * S_box[1] + L[2, 2] * S_box[2])
    y_iv = _iv_sqr(d1) + _iv_sqr(d2)
    y_lo_val = max(0.0, y_iv.lo)
    y_hi_val = y_iv.hi
    if !isfinite(y_lo_val) || !isfinite(y_hi_val)
        return Tuple{UInt8,NTuple{2,Iv},NTuple{4,Iv}}[], true
    end

    # Upper bound on r from h(r) = y_hi_val
    r_max = max(
        sp.r_turn_hi_iv.hi + 2.0, cbrt(y_hi_val / (sp.β * sp.β)) + abs(sp.δ / sp.β) + 2.0
    )
    while isfinite(r_max) && _h_duff_iv(Iv(r_max), sp.δ, sp.γ, sp.β).lo < y_hi_val
        r_max *= 2.0
    end
    isfinite(r_max) || return Tuple{UInt8,NTuple{2,Iv},NTuple{4,Iv}}[], true

    r_intervals = Tuple{UInt8,Float64,Float64}[]
    hit_fold = false
    if !sp.is_bistable
        rl = _invert_h_rigorous(sp.δ, sp.γ, sp.β, y_lo_val, 0.0, r_max, true, true)
        rh = _invert_h_rigorous(sp.δ, sp.γ, sp.β, y_hi_val, 0.0, r_max, true, false)
        push!(r_intervals, (0x01, rl, rh))
    else
        rlo_min, rlo_max = sp.r_turn_lo_iv.lo, sp.r_turn_lo_iv.hi
        rhi_min, rhi_max = sp.r_turn_hi_iv.lo, sp.r_turn_hi_iv.hi
        yhi_lo, yhi_hi = sp.y_turn_hi_iv.lo, sp.y_turn_hi_iv.hi
        ylo_lo, ylo_hi = sp.y_turn_lo_iv.lo, sp.y_turn_lo_iv.hi

        # Branch 1 (strictly increasing on [0, rlo_min]; fold band [rlo_min, rlo_max])
        if y_lo_val <= yhi_hi
            touches_hi = (y_hi_val >= yhi_lo)
            touches_hi && (hit_fold = true)
            rl = if y_lo_val >= yhi_lo
                rlo_min
            else
                _invert_h_rigorous(sp.δ, sp.γ, sp.β, y_lo_val, 0.0, rlo_min, true, true)
            end
            rh = if touches_hi
                rlo_max
            else
                _invert_h_rigorous(sp.δ, sp.γ, sp.β, y_hi_val, 0.0, rlo_min, true, false)
            end
            rl <= rh && push!(r_intervals, (0x01, rl, rh))
        end
        # Branch 2 (strictly decreasing on [rlo_max, rhi_min]; fold bands on both ends)
        if y_hi_val >= ylo_lo && y_lo_val <= yhi_hi
            touches_hi = (y_hi_val >= yhi_lo)
            touches_lo = (y_lo_val <= ylo_hi)
            (touches_hi || touches_lo) && (hit_fold = true)
            rl = if touches_hi || rlo_max >= rhi_min
                rlo_min
            else
                _invert_h_rigorous(sp.δ, sp.γ, sp.β, y_hi_val, rlo_max, rhi_min, false, true)
            end
            rh = if touches_lo || rlo_max >= rhi_min
                rhi_max
            else
                _invert_h_rigorous(sp.δ, sp.γ, sp.β, y_lo_val, rlo_max, rhi_min, false, false)
            end
            rl <= rh && push!(r_intervals, (0x02, rl, rh))
        end
        # Branch 3 (strictly increasing on [rhi_max, r_max]; fold band [rhi_min, rhi_max])
        if y_hi_val >= ylo_lo
            touches_lo = (y_lo_val <= ylo_hi)
            touches_lo && (hit_fold = true)
            rl = if touches_lo
                rhi_min
            else
                _invert_h_rigorous(sp.δ, sp.γ, sp.β, y_lo_val, rhi_max, r_max, true, true)
            end
            rh = if y_hi_val <= ylo_hi
                rhi_max
            else
                _invert_h_rigorous(sp.δ, sp.γ, sp.β, y_hi_val, rhi_max, r_max, true, false)
            end
            rl <= rh && push!(r_intervals, (0x03, rl, rh))
        end
    end

    # Map each r_iv = [rl, rh] to exact x_iv = (M(r))^{-1} d and Jacobian dx/dS = -(J_site)^{-1} L_to_hub
    out = Tuple{UInt8,NTuple{2,Iv},NTuple{4,Iv}}[]
    g_signed = sp.sign_J * sp.γ
    for (bid, rl, rh) in r_intervals
        r_iv = Iv(rl, rh)
        a_iv = Iv(sp.δ) + sp.β * r_iv
        denom = _iv_sqr(a_iv) + _iv_sqr(Iv(g_signed))
        # M = [a -g; g a] => M^{-1} = [a g; -g a] / (a^2 + g^2)
        u_iv = (a_iv * d1 + g_signed * d2) / denom
        v_iv = (-g_signed * d1 + a_iv * d2) / denom

        # Site Jacobian J_site(u, v) = [δ + β(3u^2+v^2)  -g + 2βuv; g + 2βuv  δ + β(u^2+3v^2)]
        u2 = _iv_sqr(u_iv)
        v2 = _iv_sqr(v_iv)
        uv2 = (2.0 * sp.β) * (u_iv * v_iv)
        j11 = Iv(sp.δ) + sp.β * (3.0 * u2 + v2)
        j12 = Iv(-g_signed) + uv2
        j21 = Iv(g_signed) + uv2
        j22 = Iv(sp.δ) + sp.β * (u2 + 3.0 * v2)
        detJ = j11 * j22 - j12 * j21
        if detJ.lo <= 0.0 && detJ.hi >= 0.0
            hit_fold = true
            push!(
                out,
                (
                    bid,
                    (u_iv, v_iv),
                    (Iv(-Inf, Inf), Iv(-Inf, Inf), Iv(-Inf, Inf), Iv(-Inf, Inf)),
                ),
            )
            continue
        end
        # -J_site^{-1} * L_to_hub
        inv_j11 = j22 / detJ
        inv_j12 = (-j12) / detJ
        inv_j21 = (-j21) / detJ
        inv_j22 = j11 / detJ
        g11 = -(inv_j11 * L[1, 1] + inv_j12 * L[2, 1])
        g12 = -(inv_j11 * L[1, 2] + inv_j12 * L[2, 2])
        g21 = -(inv_j21 * L[1, 1] + inv_j22 * L[2, 1])
        g22 = -(inv_j21 * L[1, 2] + inv_j22 * L[2, 2])
        push!(out, (bid, (u_iv, v_iv), (g11, g12, g21, g22)))
    end
    return out, hit_fold
end

# Point evaluation of one site's branch (given branch index or nearest to x_hint) in Float64
function _site_point_branch(
    sp::_DuffingSiteParams, S::NTuple{2,Float64}, x_hint::NTuple{2,Float64}
)::Tuple{NTuple{2,Float64},NTuple{4,Float64},Bool}
    L = sp.L_to_hub
    d1 = sp.b[1] - (L[1, 1] * S[1] + L[1, 2] * S[2])
    d2 = sp.b[2] - (L[2, 1] * S[1] + L[2, 2] * S[2])
    g_signed = sp.sign_J * sp.γ
    u, v = x_hint
    for _ in 1:15
        r2 = u * u + v * v
        f1 = (sp.δ + sp.β * r2) * u - g_signed * v - d1
        f2 = g_signed * u + (sp.δ + sp.β * r2) * v - d2
        max(abs(f1), abs(f2)) < 1e-14 && break
        j11 = sp.δ + sp.β * (3.0 * u * u + v * v)
        j12 = -g_signed + 2.0 * sp.β * u * v
        j21 = g_signed + 2.0 * sp.β * u * v
        j22 = sp.δ + sp.β * (u * u + 3.0 * v * v)
        detJ = j11 * j22 - j12 * j21
        abs(detJ) < 1e-14 && return (u, v), (0.0, 0.0, 0.0, 0.0), false
        du = (j22 * f1 - j12 * f2) / detJ
        dv = (-j21 * f1 + j11 * f2) / detJ
        u -= du
        v -= dv
    end
    r2 = u * u + v * v
    j11 = sp.δ + sp.β * (3.0 * u * u + v * v)
    j12 = -g_signed + 2.0 * sp.β * u * v
    j21 = g_signed + 2.0 * sp.β * u * v
    j22 = sp.δ + sp.β * (u * u + 3.0 * v * v)
    detJ = j11 * j22 - j12 * j21
    abs(detJ) < 1e-14 && return (u, v), (0.0, 0.0, 0.0, 0.0), false
    inv11 = j22 / detJ
    inv12 = -j12 / detJ
    inv21 = -j21 / detJ
    inv22 = j11 / detJ
    g11 = -(inv11 * L[1, 1] + inv12 * L[2, 1])
    g12 = -(inv11 * L[1, 2] + inv12 * L[2, 2])
    g21 = -(inv21 * L[1, 1] + inv22 * L[2, 1])
    g22 = -(inv21 * L[1, 2] + inv22 * L[2, 2])
    return (u, v), (g11, g12, g21, g22), true
end

# Certified 2D Krawczyk Branch-and-Bound for Block-Diagonal Cavity-Bus Stars!
function _krawczyk_bnb!(
    elim::_DecoupledFiberEliminator; max_boxes::Int=200_000, tol::Float64=1e-10
)::Tuple{Vector{Vector{Float64}},Int,Int}
    n_sites = length(elim.sites)
    init_box = Iv[Iv(-elim.R_hub, elim.R_hub), Iv(-elim.R_hub, elim.R_hub)]
    pq = _BoxHeap{Vector{Iv}}()
    _heap_push!(pq, maximum(_iv_wid, init_box), init_box)

    cert_entries = Tuple{Vector{Iv},Vector{UInt8}}[]
    roots = Vector{Float64}[]
    boxes_processed = 0
    boxes_unverified = 0
    min_w = max(tol * 1e-2, 1e-11)
    max_branch_combos = 2048

    while !isempty(pq) && boxes_processed < max_boxes
        box = _heap_pop!(pq)
        boxes_processed += 1
        mw = maximum(_iv_wid, box)

        # Compute exact tagged interval fiber branches for every site
        all_branches = Vector{Vector{Tuple{UInt8,NTuple{2,Iv},NTuple{4,Iv}}}}(
            undef, n_sites
        )
        site_hit_fold = falses(n_sites)
        total_combos = 1
        any_fold = false
        too_many = false
        for i in 1:n_sites
            brs, hf = _site_fiber_branches(elim.sites[i], box)
            all_branches[i] = brs
            site_hit_fold[i] = hf
            any_fold |= hf
            nb = length(brs)
            if nb == 0
                total_combos = 0
                break
            end
            if nb > fld(max_branch_combos, max(1, total_combos))
                too_many = true
            else
                total_combos *= nb
            end
        end
        if total_combos == 0
            if any_fold
                # Non-finite or unresolved fold enclosure: bisect rather than drop
                if mw <= min_w
                    boxes_unverified += 1
                else
                    b_dim = _iv_wid(box[1]) >= _iv_wid(box[2]) ? 1 : 2
                    m_pt = box[b_dim].lo + 0.493 * _iv_wid(box[b_dim])
                    b1, b2 = copy(box), copy(box)
                    b1[b_dim] = Iv(box[b_dim].lo, m_pt)
                    b2[b_dim] = Iv(m_pt, box[b_dim].hi)
                    _heap_push!(pq, maximum(_iv_wid, b1), b1)
                    _heap_push!(pq, maximum(_iv_wid, b2), b2)
                end
            end
            continue
        end

        # If too many branch combinations on a wide box, bisect S first to narrow [y_i]
        if too_many
            if mw <= min_w
                boxes_unverified += 1
                continue
            end
            b_dim = _iv_wid(box[1]) >= _iv_wid(box[2]) ? 1 : 2
            m_pt = box[b_dim].lo + 0.493 * _iv_wid(box[b_dim])
            b1 = copy(box)
            b2 = copy(box)
            b1[b_dim] = Iv(box[b_dim].lo, m_pt)
            b2[b_dim] = Iv(m_pt, box[b_dim].hi)
            _heap_push!(pq, maximum(_iv_wid, b1), b1)
            _heap_push!(pq, maximum(_iv_wid, b2), b2)
            continue
        end

        # Separate unique-branch sites (summed once!) from multi-branch sites
        base_f1 = Iv(-elim.b_hub[1]) + elim.L_hub[1, 1] * box[1] + elim.L_hub[1, 2] * box[2]
        base_f2 = Iv(-elim.b_hub[2]) + elim.L_hub[2, 1] * box[1] + elim.L_hub[2, 2] * box[2]
        base_j11 = Iv(elim.L_hub[1, 1])
        base_j12 = Iv(elim.L_hub[1, 2])
        base_j21 = Iv(elim.L_hub[2, 1])
        base_j22 = Iv(elim.L_hub[2, 2])

        multi_idx = Int[]
        for i in 1:n_sites
            if length(all_branches[i]) == 1
                Lf = elim.sites[i].L_from_site
                _, (u_iv, v_iv), (g11, g12, g21, g22) = all_branches[i][1]
                base_f1 = base_f1 + Lf[1, 1] * u_iv + Lf[1, 2] * v_iv
                base_f2 = base_f2 + Lf[2, 1] * u_iv + Lf[2, 2] * v_iv
                base_j11 = base_j11 + Lf[1, 1] * g11 + Lf[1, 2] * g21
                base_j12 = base_j12 + Lf[1, 1] * g12 + Lf[1, 2] * g22
                base_j21 = base_j21 + Lf[2, 1] * g11 + Lf[2, 2] * g21
                base_j22 = base_j22 + Lf[2, 1] * g12 + Lf[2, 2] * g22
            else
                push!(multi_idx, i)
            end
        end

        # Enumerate branch combinations across multi-branch sites
        n_multi = length(multi_idx)
        choice = ones(Int, n_multi)
        needs_split = false
        cS = Float64[_iv_mid(box[1]), _iv_mid(box[2])]
        cS_iv = Iv[Iv(cS[1]), Iv(cS[2])]

        for combo in 1:total_combos
            # Quick interval inclusion test 0 in R_hub(box)
            f1, f2 = base_f1, base_f2
            j11, j12, j21, j22 = base_j11, base_j12, base_j21, base_j22
            for m in 1:n_multi
                si = multi_idx[m]
                Lf = elim.sites[si].L_from_site
                _, (u_iv, v_iv), (g11, g12, g21, g22) = all_branches[si][choice[m]]
                f1 = f1 + Lf[1, 1] * u_iv + Lf[1, 2] * v_iv
                f2 = f2 + Lf[2, 1] * u_iv + Lf[2, 2] * v_iv
                j11 = j11 + Lf[1, 1] * g11 + Lf[1, 2] * g21
                j12 = j12 + Lf[1, 1] * g12 + Lf[1, 2] * g22
                j21 = j21 + Lf[2, 1] * g11 + Lf[2, 2] * g21
                j22 = j22 + Lf[2, 1] * g12 + Lf[2, 2] * g22
            end

            if any(isnan, (f1.lo, f1.hi, f2.lo, f2.hi))
                needs_split = true
            elseif (f1.lo <= 0.0 && f1.hi >= 0.0) && (f2.lo <= 0.0 && f2.hi >= 0.0)
                # MVT / Krawczyk is valid ONLY when no site crossed a fold on box AND all Jacobian entries are finite
                jac_ok =
                    !any_fold && all(
                        isfinite,
                        (j11.lo, j11.hi, j12.lo, j12.hi, j21.lo, j21.hi, j22.lo, j22.hi),
                    )
                if jac_ok
                    rc1 =
                        Iv(-elim.b_hub[1]) +
                        elim.L_hub[1, 1] * cS_iv[1] +
                        elim.L_hub[1, 2] * cS_iv[2]
                    rc2 =
                        Iv(-elim.b_hub[2]) +
                        elim.L_hub[2, 1] * cS_iv[1] +
                        elim.L_hub[2, 2] * cS_iv[2]
                    site_mids = Vector{NTuple{2,Float64}}(undef, n_sites)
                    combo_bids = Vector{UInt8}(undef, n_sites)
                    mid_ok = true
                    for i in 1:n_sites
                        bi = 1
                        if length(all_branches[i]) > 1
                            pos_m = findfirst(==(i), multi_idx)
                            bi = choice[pos_m]
                        end
                        bid_i, _, _ = all_branches[i][bi]
                        combo_bids[i] = bid_i
                        # Re-evaluate at point cS_iv and match by exact canonical branch_id!
                        br_c, hf_c = _site_fiber_branches(elim.sites[i], cS_iv)
                        if hf_c
                            mid_ok = false
                            break
                        end
                        picked = 0
                        n_match = 0
                        for (k, (bk, _, _)) in enumerate(br_c)
                            if bk == bid_i
                                picked = k
                                n_match += 1
                            end
                        end
                        if n_match != 1
                            mid_ok = false
                            break
                        end
                        _, (uc, vc), _ = br_c[picked]
                        site_mids[i] = (_iv_mid(uc), _iv_mid(vc))
                        Lf = elim.sites[i].L_from_site
                        rc1 = rc1 + Lf[1, 1] * uc + Lf[1, 2] * vc
                        rc2 = rc2 + Lf[2, 1] * uc + Lf[2, 2] * vc
                    end

                    if mid_ok
                        box_loc = copy(box)
                        DR_loc = Matrix{Iv}(undef, 2, 2)
                        DR_loc[1, 1] = j11
                        DR_loc[1, 2] = j12
                        DR_loc[2, 1] = j21
                        DR_loc[2, 2] = j22
                        st = _krawczyk_nd!(box_loc, cS, Iv[rc1, rc2], DR_loc)
                        if st == 1
                            # Deduplicate strictly by overlapping certified box + identical branch IDs
                            dup_cert = false
                            for (cb, cbids) in cert_entries
                                if cbids == combo_bids && _boxes_overlap(cb, box_loc)
                                    dup_cert = true
                                    break
                                end
                            end
                            if !dup_cert
                                push!(cert_entries, (copy(box_loc), combo_bids))
                                # Polish in Float64, keeping iterate strictly inside box_loc
                                S_cur = (cS[1], cS[2])
                                xs_cur = copy(site_mids)
                                for _ in 1:15
                                    rf1 =
                                        elim.L_hub[1, 1] * S_cur[1] +
                                        elim.L_hub[1, 2] * S_cur[2] - elim.b_hub[1]
                                    rf2 =
                                        elim.L_hub[2, 1] * S_cur[1] +
                                        elim.L_hub[2, 2] * S_cur[2] - elim.b_hub[2]
                                    dr11 = elim.L_hub[1, 1]
                                    dr12 = elim.L_hub[1, 2]
                                    dr21 = elim.L_hub[2, 1]
                                    dr22 = elim.L_hub[2, 2]
                                    all_p_ok = true
                                    for i in 1:n_sites
                                        xi, (g11, g12, g21, g22), pok = _site_point_branch(
                                            elim.sites[i], S_cur, xs_cur[i]
                                        )
                                        pok || (all_p_ok=false; break)
                                        xs_cur[i] = xi
                                        Lf = elim.sites[i].L_from_site
                                        rf1 += Lf[1, 1] * xi[1] + Lf[1, 2] * xi[2]
                                        rf2 += Lf[2, 1] * xi[1] + Lf[2, 2] * xi[2]
                                        dr11 += Lf[1, 1] * g11 + Lf[1, 2] * g21
                                        dr12 += Lf[1, 1] * g12 + Lf[1, 2] * g22
                                        dr21 += Lf[2, 1] * g11 + Lf[2, 2] * g21
                                        dr22 += Lf[2, 1] * g12 + Lf[2, 2] * g22
                                    end
                                    all_p_ok || break
                                    max(abs(rf1), abs(rf2)) < 1e-13 && break
                                    detD = dr11 * dr22 - dr12 * dr21
                                    abs(detD) < 1e-14 && break
                                    dS1 = (dr22 * rf1 - dr12 * rf2) / detD
                                    dS2 = (-dr21 * rf1 + dr11 * rf2) / detD
                                    S_next = (S_cur[1] - dS1, S_cur[2] - dS2)
                                    if !(
                                        _iv_in(S_next[1], box_loc[1]) &&
                                        _iv_in(S_next[2], box_loc[2])
                                    )
                                        break
                                    end
                                    S_cur = S_next
                                end
                                if !(
                                    _iv_in(S_cur[1], box_loc[1]) &&
                                    _iv_in(S_cur[2], box_loc[2])
                                )
                                    S_cur = (cS[1], cS[2])
                                    xs_cur = site_mids
                                end
                                # Reconstruct full solution vector in original problem coordinates
                                x_flat = zeros(Float64, elim.net.nvars)
                                oh = elim.net.site_offset[elim.hub_site]
                                x_flat[oh + 1] = S_cur[1]
                                x_flat[oh + 2] = S_cur[2]
                                for i in 1:n_sites
                                    s_id = elim.sites[i].site_idx
                                    os = elim.net.site_offset[s_id]
                                    x_flat[os + 1] = xs_cur[i][1]
                                    x_flat[os + 2] = xs_cur[i][2]
                                end
                                x_prob = Vector{Float64}(undef, elim.orig_nvars)
                                @inbounds for k in 1:elim.orig_nvars
                                    x_prob[elim.net.flat_to_prob[k]] = x_flat[k]
                                end
                                push!(roots, x_prob)
                            end
                        elseif st == -1
                            needs_split = true
                        end
                    else
                        needs_split = true
                    end
                else
                    needs_split = true
                end
            end

            # Advance mixed-radix branch index
            for m in 1:n_multi
                choice[m] += 1
                if choice[m] <= length(all_branches[multi_idx[m]])
                    break
                else
                    choice[m] = 1
                end
            end
        end

        if needs_split
            if mw <= min_w
                boxes_unverified += 1
                continue
            end
            b_dim = _iv_wid(box[1]) >= _iv_wid(box[2]) ? 1 : 2
            m_pt = box[b_dim].lo + 0.493 * _iv_wid(box[b_dim])
            b1 = copy(box)
            b2 = copy(box)
            b1[b_dim] = Iv(box[b_dim].lo, m_pt)
            b2[b_dim] = Iv(m_pt, box[b_dim].hi)
            _heap_push!(pq, maximum(_iv_wid, b1), b1)
            _heap_push!(pq, maximum(_iv_wid, b2), b2)
        end
    end
    boxes_unverified += length(pq)
    return roots, boxes_processed, boxes_unverified
end
