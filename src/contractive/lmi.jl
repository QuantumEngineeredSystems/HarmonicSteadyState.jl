# Sitewise polynomial model extraction and < 10 ms Auto-Partitioner + Rump Cholesky LMI
# for Solver 2 (`ContractiveReduction`). Zero external dependencies (no SparseArrays/Graphs).

# Site nonlinearity type code (concrete enum, zero Symbol/Any dispatch)
module _SiteNLKind
@enum T::UInt8 begin
    LINEAR = 0           # purely linear mode (alpha = 0)
    CUBIC_VDP = 1        # 2D (u, v): (beta3*r^2*u - eta3*r^2*v, eta3*r^2*u + beta3*r^2*v)
    QUINTIC_CQ = 2       # 2D (u, v): (beta3*r^2 + beta5*r^4)*(u, v)
    DC_H01 = 3           # 3D (a0, u, v): beta2*x^2 + alpha3*x^3 in H=[0,1]
end
end

struct _SiteSpec
    kind::_SiteNLKind.T
    var_indices::Vector{Int}    # 2 indices (u, v) or 3 indices (a0, u, v)
    # 2D site parameters
    β3::Float64                 # coeff of r^2 * u in eq_u (3/4 * alpha)
    η3::Float64                 # coeff of -r^2 * v in eq_u, +r^2 * u in eq_v (1/4 * eta * w)
    β5::Float64                 # coeff of r^4 * u in eq_u (5/8 * alpha5)
    # 3D H=[0,1] site parameters
    β_quad::Float64             # quadratic coeff beta in beta*x^2
    α_cub::Float64              # cubic coeff alpha in alpha*x^3
    # Cone geometry in angle phi: cos(phi - cone_center) >= cone_cos_min
    cone_center::Float64
    cone_cos_min::Float64
    # Self linear block L_{ss} (d x d) and drive vector b_s (d)
    L_self::Matrix{Float64}
    b_self::Vector{Float64}
end

struct _ContractiveNetwork
    nvars::Int
    n_sites::Int
    sites::Vector{_SiteSpec}
    # Off-diagonal coupling blocks: off_blocks[s] = [(s', L_{s, s'})] for s' != s
    off_blocks::Vector{Vector{Tuple{Int,Matrix{Float64}}}}
    # Symmetric neighbor list for graph degree/Sinkhorn
    adj_sites::Vector{Vector{Int}}
    # Flat offsets: site s occupies variable indices var_indices (we store permuted flat coords)
    site_offset::Vector{Int}
    site_dim::Vector{Int}
    # Permutation from flat block-ordered coords back to problem variable order
    flat_to_prob::Vector{Int}
    prob_to_flat::Vector{Int}
end

# Extract sitewise contractive network from `problem` at real parameter vector `p`.
# Returns `(_ContractiveNetwork, "")` on success or `(nothing, reason)` if unsupported.
function _extract_contractive_network(
    problem::HomotopyContinuationProblem, p::AbstractVector{<:Real}
)::Tuple{Union{Nothing,_ContractiveNetwork},String}
    fixed_sys = HC.fix_parameters(problem.system, Float64[Float64(x) for x in p])
    vars = collect(HC.variables(fixed_sys))
    exprs = HC.expressions(fixed_sys)
    nvars = length(vars)
    length(exprs) == nvars || return nothing, "non-square system"

    # Check real coefficients
    supports, coeffs = SLP.support_coefficients(exprs, vars)
    for cs in coeffs, c in cs
        abs(imag(c)) <= 1e-12 || return nothing, "complex polynomial coefficients"
    end

    # Group variables into sites (2D pairs or 3D H=[0,1] triples)
    site_var_groups = Vector{Vector{Int}}()
    eom = source(problem)
    if eom isa HarmonicEquation && length(eom.variables) == nvars
        hvars = eom.variables
        used = falses(nvars)
        # First pair (CosineQuadrature, SineQuadrature) or (RealPart, ImaginaryPart)
        for i in 1:nvars
            used[i] && continue
            hv = hvars[i]
            pkind = if hv.kind == CosineQuadrature
                SineQuadrature
            elseif hv.kind == RealPart
                ImaginaryPart
            else
                continue
            end
            j = findfirst(
                k ->
                    !used[k] &&
                    hvars[k].kind == pkind &&
                    isequal(hvars[k].natural_variable, hv.natural_variable) &&
                    isequal(hvars[k].ω, hv.ω),
                1:nvars,
            )
            isnothing(j) && continue
            # Check if there is a ZeroHarmonic for the same natural variable (H = [0, 1])
            z0 = findfirst(
                k ->
                    !used[k] &&
                    hvars[k].kind == ZeroHarmonic &&
                    isequal(hvars[k].natural_variable, hv.natural_variable),
                1:nvars,
            )
            if !isnothing(z0)
                push!(site_var_groups, Int[z0, i, j])
                used[z0] = true
                used[i] = true
                used[j] = true
            else
                push!(site_var_groups, Int[i, j])
                used[i] = true
                used[j] = true
            end
        end
        if !all(used)
            return nothing, "unpaired scalar variables not in H=[0,1] or H=[1] blocks"
        end
    else
        # Fallback for explicitly constructed systems: pair consecutive (1,2), (3,4), ...
        iseven(nvars) ||
            return nothing, "odd number of variables without HarmonicEquation metadata"
        for i in 1:2:nvars
            push!(site_var_groups, Int[i, i + 1])
        end
    end

    n_sites = length(site_var_groups)
    var_to_site = zeros(Int, nvars)
    var_to_local = zeros(Int, nvars)
    flat_to_prob = Int[]
    prob_to_flat = zeros(Int, nvars)
    site_offset = Vector{Int}(undef, n_sites)
    site_dim = Vector{Int}(undef, n_sites)
    for (s, grp) in enumerate(site_var_groups)
        site_offset[s] = length(flat_to_prob)
        site_dim[s] = length(grp)
        for (loc, v) in enumerate(grp)
            var_to_site[v] = s
            var_to_local[v] = loc
            push!(flat_to_prob, v)
            prob_to_flat[v] = length(flat_to_prob)
        end
    end

    # Extract linear matrix L, constant vector b (F = L x + N(x) - b), and nonlinear terms
    L_full = zeros(Float64, nvars, nvars)
    b_full = zeros(Float64, nvars)
    sites = Vector{_SiteSpec}(undef, n_sites)

    for s in 1:n_sites
        grp = site_var_groups[s]
        d = length(grp)
        # Collect nonlinear monomials strictly within site s
        nl_terms = [Dict{NTuple{3,Int},Float64}() for _ in 1:d]
        for (loc_eq, eq_idx) in enumerate(grp)
            exps = supports[eq_idx]
            cs = coeffs[eq_idx]
            for col in 1:size(exps, 2)
                c = real(cs[col])
                abs(c) <= 1e-15 && continue
                tot = 0
                nz_v = 0
                all_in_s = true
                for v in 1:nvars
                    e = Int(exps[v, col])
                    e == 0 && continue
                    tot += e
                    nz_v = v
                    var_to_site[v] != s && (all_in_s = false)
                end
                if tot == 0
                    b_full[eq_idx] -= c # F = Lx + N(x) - b => constant term is -b
                elseif tot == 1
                    L_full[eq_idx, nz_v] += c
                else
                    all_in_s || return nothing, "cross-site nonlinear coupling detected"
                    e1 = Int(exps[grp[1], col])
                    e2 = Int(exps[grp[2], col])
                    e3 = d == 3 ? Int(exps[grp[3], col]) : 0
                    key = (e1, e2, e3)
                    nl_terms[loc_eq][key] = get(nl_terms[loc_eq], key, 0.0) + c
                end
            end
        end

        L_self = Matrix{Float64}(undef, d, d)
        b_self = Vector{Float64}(undef, d)
        for i in 1:d
            b_self[i] = b_full[grp[i]]
            for j in 1:d
                L_self[i, j] = L_full[grp[i], grp[j]]
            end
        end

        if d == 2
            # Match 2D site nonlinearity:
            # eq 1: (β3*(u^2+v^2) + β5*(u^2+v^2)^2)*u - η3*(u^2+v^2)*v
            # eq 2: η3*(u^2+v^2)*u + (β3*(u^2+v^2) + β5*(u^2+v^2)^2)*v
            t1 = nl_terms[1]
            t2 = nl_terms[2]
            if isempty(t1) && isempty(t2)
                sites[s] = _SiteSpec(
                    _SiteNLKind.LINEAR,
                    grp,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    -1.0,
                    L_self,
                    b_self,
                )
            else
                β3 = get(t1, (3, 0, 0), 0.0)
                η3 = get(t2, (3, 0, 0), 0.0)
                β5 = get(t1, (5, 0, 0), 0.0)
                # Verify exact isotropic cubic/VdP/quintic polynomial match
                tol = 1e-9 * max(1.0, abs(β3), abs(η3), abs(β5))
                exp1 = Dict{NTuple{3,Int},Float64}(
                    (3, 0, 0) => β3,
                    (1, 2, 0) => β3,
                    (2, 1, 0) => -η3,
                    (0, 3, 0) => -η3,
                    (5, 0, 0) => β5,
                    (3, 2, 0) => 2.0 * β5,
                    (1, 4, 0) => β5,
                )
                exp2 = Dict{NTuple{3,Int},Float64}(
                    (3, 0, 0) => η3,
                    (1, 2, 0) => η3,
                    (2, 1, 0) => β3,
                    (0, 3, 0) => β3,
                    (4, 1, 0) => β5,
                    (2, 3, 0) => 2.0 * β5,
                    (0, 5, 0) => β5,
                )
                ok_nl = true
                for (k, v) in t1
                    abs(v - get(exp1, k, 0.0)) <= tol || (ok_nl=false; break)
                end
                for (k, v) in exp1
                    abs(v - get(t1, k, 0.0)) <= tol || (ok_nl=false; break)
                end
                for (k, v) in t2
                    abs(v - get(exp2, k, 0.0)) <= tol || (ok_nl=false; break)
                end
                for (k, v) in exp2
                    abs(v - get(t2, k, 0.0)) <= tol || (ok_nl=false; break)
                end
                ok_nl || return nothing, "non-isotropic 2D local nonlinearity at site $s"

                if abs(β5) <= 1e-14
                    θ = atan(η3, β3)
                    sites[s] = _SiteSpec(
                        _SiteNLKind.CUBIC_VDP,
                        grp,
                        β3,
                        η3,
                        0.0,
                        0.0,
                        0.0,
                        θ,
                        0.5,
                        L_self,
                        b_self,
                    )
                else
                    abs(η3) <= 1e-12 ||
                        return nothing, "combined quintic + nonlinear damping not supported"
                    θ = β5 > 0.0 ? 0.0 : Float64(π)
                    cmin = (β3 * β5 < 0.0) ? (2.0 / 3.0 + 1e-3) : (2.0 / 3.0)
                    sites[s] = _SiteSpec(
                        _SiteNLKind.QUINTIC_CQ,
                        grp,
                        β3,
                        0.0,
                        β5,
                        0.0,
                        0.0,
                        θ,
                        cmin,
                        L_self,
                        b_self,
                    )
                end
            end
        elseif d == 3
            # Match H=[0, 1] (a0, u, v) nonlinearity: beta*x^2 + alpha*x^3
            t0, t1, t2 = nl_terms[1], nl_terms[2], nl_terms[3]
            if isempty(t0) && isempty(t1) && isempty(t2)
                sites[s] = _SiteSpec(
                    _SiteNLKind.LINEAR,
                    grp,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    -1.0,
                    L_self,
                    b_self,
                )
            else
                β_q = get(t0, (2, 0, 0), 0.0)
                α_c = get(t0, (3, 0, 0), 0.0)
                abs(α_c) > 1e-14 ||
                    return nothing, "H=[0,1] site $s lacks cubic stabilizing term"
                tol = 1e-9 * max(1.0, abs(β_q), abs(α_c))
                exp0 = Dict{NTuple{3,Int},Float64}(
                    (2, 0, 0) => β_q,
                    (0, 2, 0) => 0.5 * β_q,
                    (0, 0, 2) => 0.5 * β_q,
                    (3, 0, 0) => α_c,
                    (1, 2, 0) => 1.5 * α_c,
                    (1, 0, 2) => 1.5 * α_c,
                )
                exp1 = Dict{NTuple{3,Int},Float64}(
                    (1, 1, 0) => 2.0 * β_q,
                    (2, 1, 0) => 3.0 * α_c,
                    (0, 3, 0) => 0.75 * α_c,
                    (0, 1, 2) => 0.75 * α_c,
                )
                exp2 = Dict{NTuple{3,Int},Float64}(
                    (1, 0, 1) => 2.0 * β_q,
                    (2, 0, 1) => 3.0 * α_c,
                    (0, 2, 1) => 0.75 * α_c,
                    (0, 0, 3) => 0.75 * α_c,
                )
                ok_nl = true
                for (td, ed) in ((t0, exp0), (t1, exp1), (t2, exp2))
                    for (k, v) in td
                        abs(v - get(ed, k, 0.0)) <= tol || (ok_nl=false; break)
                    end
                    for (k, v) in ed
                        abs(v - get(td, k, 0.0)) <= tol || (ok_nl=false; break)
                    end
                    ok_nl || break
                end
                ok_nl || return nothing, "non-standard H=[0,1] nonlinearity at site $s"
                θ = α_c > 0.0 ? 0.0 : Float64(π)
                # Kantorovich cone for orthonormal H=[0,1]: |phi - theta| <= 25.83 deg
                sites[s] = _SiteSpec(
                    _SiteNLKind.DC_H01,
                    grp,
                    0.0,
                    0.0,
                    0.0,
                    β_q,
                    α_c,
                    θ,
                    0.9001,
                    L_self,
                    b_self,
                )
            end
        else
            return nothing, "unsupported site block dimension $d"
        end
    end

    # Extract off-diagonal coupling blocks
    off_blocks = [Tuple{Int,Matrix{Float64}}[] for _ in 1:n_sites]
    adj_sets = [Set{Int}() for _ in 1:n_sites]
    for s1 in 1:n_sites
        g1 = site_var_groups[s1]
        d1 = length(g1)
        for s2 in 1:n_sites
            s1 == s2 && continue
            g2 = site_var_groups[s2]
            d2 = length(g2)
            nz = false
            for j in 1:d2, i in 1:d1
                if abs(L_full[g1[i], g2[j]]) > 1e-15
                    nz = true
                    break
                end
            end
            nz || continue
            blk = Matrix{Float64}(undef, d1, d2)
            for j in 1:d2, i in 1:d1
                blk[i, j] = L_full[g1[i], g2[j]]
            end
            push!(off_blocks[s1], (s2, blk))
            push!(adj_sets[s1], s2)
            push!(adj_sets[s2], s1)
        end
    end
    adj_sites = [sort!(collect(st)) for st in adj_sets]

    return _ContractiveNetwork(
        nvars,
        n_sites,
        sites,
        off_blocks,
        adj_sites,
        site_offset,
        site_dim,
        flat_to_prob,
        prob_to_flat,
    ),
    ""
end

# ---------------------------------------------------------------------------
# Cone Projection, Exact Self-Margin, & Nonlinear Shift (Traps #6 & #7)
# ---------------------------------------------------------------------------

function _wrap_angle_near(φ::Float64, center::Float64)::Float64
    d = mod(φ - center + Float64(π), 2.0 * Float64(π)) - Float64(π)
    return center + d
end

function _project_cone(site::_SiteSpec, φ::Float64)::Float64
    site.kind == _SiteNLKind.LINEAR && return φ
    # Stay strictly inside the cone by 1e-9 rad so outward-rounded _iv_cos.lo >= cone_cos_min
    max_d = max(0.0, acos(clamp(site.cone_cos_min, -1.0, 1.0)) - 1e-9)
    d = mod(φ - site.cone_center + Float64(π), 2.0 * Float64(π)) - Float64(π)
    return site.cone_center + clamp(d, -max_d, max_d)
end

# Exact lower-bound shift subtracted from S_{ss} (Trap #6 competing CQ, Trap #7 H=[0,1] beta*x^2)
function _site_nl_shift(site::_SiteSpec, φ::Float64)::Float64
    if site.kind == _SiteNLKind.QUINTIC_CQ && site.β3 * site.β5 < 0.0
        c = cos(φ - site.cone_center)
        c <= 2.0 / 3.0 + 1e-9 && return Inf
        num = site.β3^2 * (2.0 * c + 1.0)^2
        den = 4.0 * abs(site.β5) * (3.0 * c - 2.0)
        return nextfloat(num / den)
    elseif site.kind == _SiteNLKind.DC_H01 && site.β_quad != 0.0
        return nextfloat(site.β_quad^2 / (3.0 * abs(site.α_cub)))
    end
    return 0.0
end

function _site_nl_shift_iv(site::_SiteSpec, φ::Float64)::Iv
    if site.kind == _SiteNLKind.QUINTIC_CQ && site.β3 * site.β5 < 0.0
        c_iv = _iv_cos(φ - site.cone_center)
        c_iv.lo <= 2.0 / 3.0 && return Iv(Inf, Inf)
        num = _iv_sqr(Iv(site.β3)) * _iv_sqr(2.0 * c_iv + 1.0)
        den = (4.0 * abs(site.β5)) * (3.0 * c_iv - 2.0)
        return num / den
    elseif site.kind == _SiteNLKind.DC_H01 && site.β_quad != 0.0
        return _iv_sqr(Iv(site.β_quad)) / Iv(3.0 * abs(site.α_cub))
    end
    return Iv(0.0)
end

# Exact optimal single-site angle and self contraction margin over the site's cone
function _opt_site_angle_and_margin(site::_SiteSpec)::Tuple{Float64,Float64}
    d = length(site.var_indices)
    L = site.L_self
    if d == 2
        δ = 0.5 * (L[1, 1] + L[2, 2])
        Γ = 0.5 * (L[2, 1] - L[1, 2])
        λ1 = 0.5 * (L[1, 1] - L[2, 2])
        λ2 = 0.5 * (L[1, 2] + L[2, 1])
        λ_abs = hypot(λ1, λ2)
        φ0 = _project_cone(site, atan(Γ, δ))
        # For competing CQ, check a few interior angles away from 2/3 pole
        if site.kind == _SiteNLKind.QUINTIC_CQ && site.β3 * site.β5 < 0.0
            best_φ = site.cone_center
            best_m = -Inf
            max_d = acos(site.cone_cos_min)
            for k in -16:16
                φ = site.cone_center + (k / 16.0) * max_d
                m = δ * cos(φ) + Γ * sin(φ) - λ_abs - _site_nl_shift(site, φ)
                if m > best_m
                    best_m = m
                    best_φ = φ
                end
            end
            return best_φ, best_m
        end
        m0 = δ * cos(φ0) + Γ * sin(φ0) - λ_abs - _site_nl_shift(site, φ0)
        return φ0, m0
    else
        # 3D H=[0,1] with orthonormal weight W = diag(2, 1, 1) and rotation R_3 = diag(1, R(phi))
        # Check margin on (u, v) subblock and DC diagonal L[1,1]
        δ = 0.5 * (L[2, 2] + L[3, 3])
        Γ = 0.5 * (L[3, 2] - L[2, 3])
        φ0 = _project_cone(site, atan(Γ, δ))
        c, s = cos(φ0), sin(φ0)
        W = Float64[2.0, 1.0, 1.0]
        R = Float64[1.0 0.0 0.0; 0.0 c s; 0.0 -s c]
        WR = LinearAlgebra.Diagonal(W) * R
        S = 0.5 * (WR * L + transpose(L) * transpose(WR))
        Dinv = LinearAlgebra.Diagonal(1.0 ./ sqrt.(W))
        m_lin = LinearAlgebra.eigmin(LinearAlgebra.Symmetric(Dinv * S * Dinv))
        return φ0, m_lin - _site_nl_shift(site, φ0)
    end
end

# ---------------------------------------------------------------------------
# Dense Outward-Rounded Rump Cholesky LMI Certification (Zero SparseArrays!)
# ---------------------------------------------------------------------------

struct _LMICertificate
    A::Vector{Int}
    U::Vector{Int}
    w_U::Vector{Float64}
    φ_U::Vector{Float64}
    μ_cert::Float64
end

function _site_weight_diag(site::_SiteSpec, ws::Float64)::Vector{Float64}
    if site.kind == _SiteNLKind.DC_H01
        return Float64[2.0 * ws, ws, ws] # orthonormal Fourier weight w_DC = 2 * w_1w (Trap #7)
    end
    return Float64[ws, ws]
end

function _site_rot_mat(site::_SiteSpec, φ::Float64)::Matrix{Float64}
    c, s = cos(φ), sin(φ)
    if site.kind == _SiteNLKind.DC_H01
        return Float64[1.0 0.0 0.0; 0.0 c s; 0.0 -s c]
    end
    return Float64[c s; -s c]
end

function _verify_rump_lmi(
    net::_ContractiveNetwork, U::Vector{Int}, w_U::Vector{Float64}, φ_U::Vector{Float64}
)::Float64
    mU = length(U)
    mU == 0 && return Inf
    # 1. Verify outward-rounded cone membership for every nonlinear site in U
    for (iu, s) in enumerate(U)
        st = net.sites[s]
        st.kind == _SiteNLKind.LINEAR && continue
        c_iv = _iv_cos(φ_U[iu] - st.cone_center)
        c_iv.lo >= st.cone_cos_min || return -1.0
        if st.kind == _SiteNLKind.QUINTIC_CQ && st.β3 * st.β5 < 0.0
            c_iv.lo > 2.0 / 3.0 || return -1.0
        end
    end

    # Compute flat offsets inside U
    u_off = Vector{Int}(undef, mU)
    u_dim = Vector{Int}(undef, mU)
    u_map = Dict{Int,Int}()
    nU = 0
    for (iu, s) in enumerate(U)
        u_off[iu] = nU
        d = net.site_dim[s]
        u_dim[iu] = d
        u_map[s] = iu
        nU += d
    end

    # 2. Fast Float64 estimate of generalized minimum eigenvalue mu_est
    S_approx = zeros(Float64, nU, nU)
    W_diag = Vector{Float64}(undef, nU)
    for (iu, s) in enumerate(U)
        st = net.sites[s]
        d = u_dim[iu]
        o = u_off[iu]
        wd = _site_weight_diag(st, w_U[iu])
        @inbounds for r in 1:d
            W_diag[o + r] = wd[r]
        end
        WR = LinearAlgebra.Diagonal(wd) * _site_rot_mat(st, φ_U[iu])
        shift = _site_nl_shift(st, φ_U[iu])
        B_self = WR * st.L_self
        @inbounds for c in 1:d, r in 1:d
            S_approx[o + r, o + c] += 0.5 * (B_self[r, c] + B_self[c, r])
        end
        if shift > 0.0
            @inbounds for r in 1:d
                S_approx[o + r, o + r] -= shift * wd[r]
            end
        end
        for (s2, L_off) in net.off_blocks[s]
            ju = get(u_map, s2, 0)
            ju == 0 && continue
            d2 = u_dim[ju]
            o2 = u_off[ju]
            B_off = 0.5 * (WR * L_off)
            @inbounds for c in 1:d2, r in 1:d
                v = B_off[r, c]
                S_approx[o + r, o2 + c] += v
                S_approx[o2 + c, o + r] += v
            end
        end
    end
    Dinv = LinearAlgebra.Diagonal(1.0 ./ sqrt.(W_diag))
    μ_est = LinearAlgebra.eigmin(LinearAlgebra.Symmetric(Dinv * S_approx * Dinv))
    μ_est <= 1e-9 && return μ_est

    # 3. Rigorous outward-rounded assembly of M = S_UU - mu_cert * W_U + Rump Cholesky test
    μ_cert = prevfloat(0.99999 * μ_est)
    M_mid = zeros(Float64, nU, nU)
    M_rad = zeros(Float64, nU, nU)

    for (iu, s) in enumerate(U)
        st = net.sites[s]
        d = u_dim[iu]
        o = u_off[iu]
        wd = _site_weight_diag(st, w_U[iu])
        c_iv = _iv_cos(φ_U[iu])
        s_iv = _iv_sin(φ_U[iu])
        WR_iv = Matrix{Iv}(undef, d, d)
        if d == 2
            w_iv = Iv(w_U[iu])
            WR_iv[1, 1] = w_iv * c_iv
            WR_iv[1, 2] = w_iv * s_iv
            WR_iv[2, 1] = w_iv * (-s_iv)
            WR_iv[2, 2] = w_iv * c_iv
        else
            w_iv = Iv(w_U[iu])
            WR_iv[1, 1] = Iv(2.0 * w_U[iu])
            WR_iv[1, 2] = Iv(0.0)
            WR_iv[1, 3] = Iv(0.0)
            WR_iv[2, 1] = Iv(0.0)
            WR_iv[2, 2] = w_iv * c_iv
            WR_iv[2, 3] = w_iv * s_iv
            WR_iv[3, 1] = Iv(0.0)
            WR_iv[3, 2] = w_iv * (-s_iv)
            WR_iv[3, 3] = w_iv * c_iv
        end
        shift_iv = _site_nl_shift_iv(st, φ_U[iu])
        # Diagonal block
        B_iv = Matrix{Iv}(undef, d, d)
        for c in 1:d, r in 1:d
            acc = Iv(0.0)
            for k in 1:d
                acc = acc + WR_iv[r, k] * Iv(st.L_self[k, c])
            end
            B_iv[r, c] = acc
        end
        for c in 1:d, r in 1:d
            val = 0.5 * (B_iv[r, c] + B_iv[c, r])
            if r == c
                val = val - (Iv(μ_cert) + shift_iv) * Iv(wd[r])
            end
            M_mid[o + r, o + c] = _iv_mid(val)
            M_rad[o + r, o + c] = _iv_rad(val)
        end
        # Off-diagonal blocks
        for (s2, L_off) in net.off_blocks[s]
            ju = get(u_map, s2, 0)
            ju == 0 && continue
            d2 = u_dim[ju]
            o2 = u_off[ju]
            for c in 1:d2, r in 1:d
                acc = Iv(0.0)
                for k in 1:d
                    acc = acc + WR_iv[r, k] * Iv(L_off[k, c])
                end
                v = 0.5 * acc
                rr = o + r
                cc = o2 + c
                old = Iv(M_mid[rr, cc] - M_rad[rr, cc], M_mid[rr, cc] + M_rad[rr, cc]) + v
                M_mid[rr, cc] = _iv_mid(old)
                M_rad[rr, cc] = _iv_rad(old)
                M_mid[cc, rr] = _iv_mid(old)
                M_rad[cc, rr] = _iv_rad(old)
            end
        end
    end

    c_n = (2.0 * nU + 2.0) * eps(Float64) / (1.0 - (2.0 * nU + 2.0) * eps(Float64))
    tr_pos = 0.0
    @inbounds for k in 1:nU
        tr_pos += max(0.0, M_mid[k, k])
    end
    α_rump = nextfloat(opnorm(M_rad, 1) + c_n * tr_pos + 1e-300)
    @inbounds for k in 1:nU
        M_mid[k, k] -= α_rump
    end
    F_chol = LinearAlgebra.cholesky!(LinearAlgebra.Symmetric(M_mid); check=false)
    return LinearAlgebra.issuccess(F_chol) ? μ_cert : -1.0
end

# 6 Sinkhorn balancing sweeps on coupling matrix |L_UU| (handles >100x non-reciprocity in <0.05 ms)
function _sinkhorn_weights(net::_ContractiveNetwork, U::Vector{Int})::Vector{Float64}
    mU = length(U)
    w = ones(Float64, mU)
    mU <= 1 && return w
    u_map = Dict{Int,Int}(U[iu] => iu for iu in 1:mU)
    # Build weighted norm matrix A_ij = ||L_{ij}||_F
    row_nbrs = [Tuple{Int,Float64}[] for _ in 1:mU]
    col_nbrs = [Tuple{Int,Float64}[] for _ in 1:mU]
    for (iu, s) in enumerate(U)
        for (s2, L_off) in net.off_blocks[s]
            ju = get(u_map, s2, 0)
            ju == 0 && continue
            nrm = LinearAlgebra.norm(L_off)
            nrm > 0.0 || continue
            push!(row_nbrs[iu], (ju, nrm))
            push!(col_nbrs[ju], (iu, nrm))
        end
    end
    for _ in 1:6
        for iu in 1:mU
            r_sum = 0.0
            for (ju, a) in row_nbrs[iu]
                r_sum += w[iu] * a
            end
            c_sum = 0.0
            for (ku, a) in col_nbrs[iu]
                c_sum += w[ku] * a
            end
            if r_sum > 1e-12 && c_sum > 1e-12
                w[iu] *= sqrt(c_sum / r_sum)
            end
        end
        # Geometric mean normalization
        gm = exp(sum(log, w) / mU)
        @inbounds for iu in 1:mU
            w[iu] = clamp(w[iu] / gm, 1e-3, 1e3)
        end
    end
    return w
end

# Optimize (w_U, φ_U) via Sinkhorn + 18-step subgradient ascent; returns (mu_cert, w_U, φ_U, min_evec_site_energy)
function _optimize_and_certify_U(
    net::_ContractiveNetwork, U::Vector{Int}
)::Tuple{Float64,Vector{Float64},Vector{Float64},Vector{Float64}}
    mU = length(U)
    mU == 0 && return Inf, Float64[], Float64[], Float64[]

    φ_U = Float64[_opt_site_angle_and_margin(net.sites[s])[1] for s in U]
    w_U = _sinkhorn_weights(net, U)

    # Fast check with Sinkhorn weights first
    μ_cert = _verify_rump_lmi(net, U, w_U, φ_U)
    if μ_cert > 0.0
        return μ_cert, w_U, φ_U, zeros(Float64, mU)
    end
    # Also try uniform weights
    w_unif = ones(Float64, mU)
    μ_unif = _verify_rump_lmi(net, U, w_unif, φ_U)
    if μ_unif > 0.0
        return μ_unif, w_unif, φ_U, zeros(Float64, mU)
    end

    # Subgradient ascent (18 steps) on (log w_U, φ_U) maximizing lambda_min(W^{-1/2} S_UU W^{-1/2})
    u_off = Vector{Int}(undef, mU)
    u_dim = Vector{Int}(undef, mU)
    u_map = Dict{Int,Int}()
    nU = 0
    for (iu, s) in enumerate(U)
        u_off[iu] = nU
        d = net.site_dim[s]
        u_dim[iu] = d
        u_map[s] = iu
        nU += d
    end

    w_cur = copy(w_U)
    φ_cur = copy(φ_U)
    last_energy = zeros(Float64, mU)
    S_mat = zeros(Float64, nU, nU)
    W_diag = Vector{Float64}(undef, nU)

    for step in 1:18
        fill!(S_mat, 0.0)
        for (iu, s) in enumerate(U)
            st = net.sites[s]
            d = u_dim[iu]
            o = u_off[iu]
            wd = _site_weight_diag(st, w_cur[iu])
            @inbounds for r in 1:d
                W_diag[o + r] = wd[r]
            end
            WR = LinearAlgebra.Diagonal(wd) * _site_rot_mat(st, φ_cur[iu])
            shift = _site_nl_shift(st, φ_cur[iu])
            B_self = WR * st.L_self
            @inbounds for c in 1:d, r in 1:d
                S_mat[o + r, o + c] += 0.5 * (B_self[r, c] + B_self[c, r])
            end
            if shift > 0.0
                @inbounds for r in 1:d
                    S_mat[o + r, o + r] -= shift * wd[r]
                end
            end
            for (s2, L_off) in net.off_blocks[s]
                ju = get(u_map, s2, 0)
                ju == 0 && continue
                d2 = u_dim[ju]
                o2 = u_off[ju]
                B_off = 0.5 * (WR * L_off)
                @inbounds for c in 1:d2, r in 1:d
                    v = B_off[r, c]
                    S_mat[o + r, o2 + c] += v
                    S_mat[o2 + c, o + r] += v
                end
            end
        end
        Dinv = LinearAlgebra.Diagonal(1.0 ./ sqrt.(W_diag))
        F_e = eigen(LinearAlgebra.Symmetric(Dinv * S_mat * Dinv))
        μ_cur = F_e.values[1]
        v_raw = F_e.vectors[:, 1]
        v = Dinv * v_raw

        # Record per-site eigenvector localization energy ||v_raw_u||^2
        for iu in 1:mU
            o = u_off[iu]
            d = u_dim[iu]
            en = 0.0
            for r in 1:d
                en += v_raw[o + r]^2
            end
            last_energy[iu] = en
        end

        if μ_cur > 1e-4
            mc = _verify_rump_lmi(net, U, w_cur, φ_cur)
            if mc > 0.0
                return mc, w_cur, φ_cur, last_energy
            end
        end

        # Compute subgradient w.r.t. log(w_iu) and φ_iu
        grad_w = zeros(Float64, mU)
        grad_φ = zeros(Float64, mU)
        for (iu, s) in enumerate(U)
            st = net.sites[s]
            d = u_dim[iu]
            o = u_off[iu]
            # Compute (L * v)_u
            lv = st.L_self * @view(v[(o + 1):(o + d)])
            for (s2, L_off) in net.off_blocks[s]
                ju = get(u_map, s2, 0)
                ju == 0 && continue
                o2 = u_off[ju]
                d2 = u_dim[ju]
                lv .+= L_off * @view(v[(o2 + 1):(o2 + d2)])
            end
            vu = @view(v[(o + 1):(o + d)])
            wd_unit = _site_weight_diag(st, 1.0)
            R = _site_rot_mat(st, φ_cur[iu])
            rv = LinearAlgebra.Diagonal(wd_unit) * (R * lv)
            vWv = sum(wd_unit[r] * vu[r]^2 for r in 1:d)
            shift = _site_nl_shift(st, φ_cur[iu])
            grad_w[iu] = w_cur[iu] * (LinearAlgebra.dot(vu, rv) - (μ_cur + shift) * vWv)

            # Angle derivative dR/dφ
            c, sn = cos(φ_cur[iu]), sin(φ_cur[iu])
            if d == 2
                drv1 = -sn * lv[1] + c * lv[2]
                drv2 = -c * lv[1] - sn * lv[2]
                grad_φ[iu] = w_cur[iu] * (vu[1] * drv1 + vu[2] * drv2)
            else
                drv2 = -sn * lv[2] + c * lv[3]
                drv3 = -c * lv[2] - sn * lv[3]
                grad_φ[iu] = w_cur[iu] * (vu[2] * drv2 + vu[3] * drv3)
            end
        end
        gn_w = LinearAlgebra.norm(grad_w)
        if gn_w > 1e-12
            step_w = 0.3 / sqrt(step)
            for iu in 1:mU
                w_cur[iu] = clamp(w_cur[iu] * exp(step_w * grad_w[iu] / gn_w), 1e-3, 1e3)
            end
            gm = exp(sum(log, w_cur) / mU)
            w_cur ./= gm
        end
        gn_φ = LinearAlgebra.norm(grad_φ)
        if gn_φ > 1e-12
            step_φ = 0.15 / sqrt(step)
            for iu in 1:mU
                φ_cur[iu] = _project_cone(
                    net.sites[U[iu]], φ_cur[iu] + step_φ * grad_φ[iu] / gn_φ
                )
            end
        end
    end

    mc = _verify_rump_lmi(net, U, w_cur, φ_cur)
    return mc, w_cur, φ_cur, last_energy
end

# < 10 ms Automatic Active/Passive Partitioner:
# 1. Mandatory active core A_0 (sites with self-margin <= 0 by Cauchy interlacing)
# 2. Spectral-localization growth promoting argmax_{u in U} ||v_u||^2 while |A| <= max_active
function _auto_partition_lmi(
    net::_ContractiveNetwork, max_active::Int
)::Tuple{Union{Nothing,_LMICertificate},String}
    A = Int[]
    U = Int[]
    for s in 1:net.n_sites
        _, m_self = _opt_site_angle_and_margin(net.sites[s])
        if m_self <= 1e-9
            push!(A, s)
        else
            push!(U, s)
        end
    end
    if length(A) > max_active
        return nothing,
        "mandatory active core size $(length(A)) exceeds max_active=$max_active"
    end

    while true
        μ_cert, w_U, φ_U, energy = _optimize_and_certify_U(net, U)
        if μ_cert > 0.0
            sort!(A)
            return _LMICertificate(A, U, w_U, φ_U, μ_cert), ""
        end
        if length(A) >= max_active || isempty(U)
            return nothing,
            "passive bath failed LMI certification within max_active=$max_active"
        end
        # Spectral-localization growth: promote highest-energy site in min-eigenvector
        best_iu = argmax(energy)
        push!(A, U[best_iu])
        deleteat!(U, best_iu)
    end
end
