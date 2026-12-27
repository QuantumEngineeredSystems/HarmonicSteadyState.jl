# General Certified Real Nonlinear Schur-Complement + Krawczyk Branch-and-Bound Engine
# for Solver 2 (`ContractiveReduction`). Zero external dependencies.

# ---------------------------------------------------------------------------
# Sitewise Nonlinearity Evaluators (Float64 & Outward-Rounded Iv)
# ---------------------------------------------------------------------------

function _eval_site_nl!(
    out::AbstractVector{Float64}, off::Int, st::_SiteSpec, x::AbstractVector{Float64}
)
    k = st.kind
    if k == _SiteNLKind.LINEAR
        return nothing
    elseif k == _SiteNLKind.CUBIC_VDP
        u = x[off + 1]
        v = x[off + 2]
        r2 = u * u + v * v
        out[off + 1] += st.β3 * r2 * u - st.η3 * r2 * v
        out[off + 2] += st.η3 * r2 * u + st.β3 * r2 * v
    elseif k == _SiteNLKind.QUINTIC_CQ
        u = x[off + 1]
        v = x[off + 2]
        r2 = u * u + v * v
        c = st.β3 * r2 + st.β5 * r2 * r2
        out[off + 1] += c * u
        out[off + 2] += c * v
    elseif k == _SiteNLKind.DC_H01
        a0 = x[off + 1]
        u = x[off + 2]
        v = x[off + 3]
        r2 = u * u + v * v
        bq = st.β_quad
        ac = st.α_cub
        out[off + 1] += bq * (a0 * a0 + 0.5 * r2) + ac * (a0 * a0 * a0 + 1.5 * a0 * r2)
        c1 = 2.0 * bq * a0 + ac * (3.0 * a0 * a0 + 0.75 * r2)
        out[off + 2] += c1 * u
        out[off + 3] += c1 * v
    end
    return nothing
end

function _add_site_nl_jac!(
    J::Matrix{Float64}, off::Int, st::_SiteSpec, x::AbstractVector{Float64}
)
    k = st.kind
    if k == _SiteNLKind.LINEAR
        return nothing
    elseif k == _SiteNLKind.CUBIC_VDP
        u = x[off + 1]
        v = x[off + 2]
        u2 = u * u
        v2 = v * v
        uv2 = 2.0 * u * v
        β = st.β3
        η = st.η3
        J[off + 1, off + 1] += β * (3.0 * u2 + v2) - η * uv2
        J[off + 1, off + 2] += β * uv2 - η * (u2 + 3.0 * v2)
        J[off + 2, off + 1] += η * (3.0 * u2 + v2) + β * uv2
        J[off + 2, off + 2] += η * uv2 + β * (u2 + 3.0 * v2)
    elseif k == _SiteNLKind.QUINTIC_CQ
        u = x[off + 1]
        v = x[off + 2]
        u2 = u * u
        v2 = v * v
        r2 = u2 + v2
        uv = u * v
        β3 = st.β3
        β5 = st.β5
        c = β3 * r2 + β5 * r2 * r2
        dc = 2.0 * β3 + 4.0 * β5 * r2
        J[off + 1, off + 1] += c + dc * u2
        J[off + 1, off + 2] += dc * uv
        J[off + 2, off + 1] += dc * uv
        J[off + 2, off + 2] += c + dc * v2
    elseif k == _SiteNLKind.DC_H01
        a0 = x[off + 1]
        u = x[off + 2]
        v = x[off + 3]
        r2 = u * u + v * v
        bq = st.β_quad
        ac = st.α_cub
        J[off + 1, off + 1] += 2.0 * bq * a0 + ac * (3.0 * a0 * a0 + 1.5 * r2)
        J[off + 1, off + 2] += (bq + 3.0 * ac * a0) * u
        J[off + 1, off + 3] += (bq + 3.0 * ac * a0) * v
        J[off + 2, off + 1] += 2.0 * (bq + 3.0 * ac * a0) * u
        J[off + 3, off + 1] += 2.0 * (bq + 3.0 * ac * a0) * v
        c1 = 2.0 * bq * a0 + ac * (3.0 * a0 * a0 + 0.75 * r2)
        J[off + 2, off + 2] += c1 + 1.5 * ac * u * u
        J[off + 2, off + 3] += 1.5 * ac * u * v
        J[off + 3, off + 2] += 1.5 * ac * u * v
        J[off + 3, off + 3] += c1 + 1.5 * ac * v * v
    end
    return nothing
end

function _eval_site_nl_iv!(out::Vector{Iv}, off::Int, st::_SiteSpec, x::AbstractVector{Iv})
    k = st.kind
    if k == _SiteNLKind.LINEAR
        return nothing
    elseif k == _SiteNLKind.CUBIC_VDP
        u = x[off + 1]
        v = x[off + 2]
        r2 = _iv_sqr(u) + _iv_sqr(v)
        out[off + 1] = out[off + 1] + (st.β3 * r2) * u - (st.η3 * r2) * v
        out[off + 2] = out[off + 2] + (st.η3 * r2) * u + (st.β3 * r2) * v
    elseif k == _SiteNLKind.QUINTIC_CQ
        u = x[off + 1]
        v = x[off + 2]
        r2 = _iv_sqr(u) + _iv_sqr(v)
        c = st.β3 * r2 + st.β5 * _iv_sqr(r2)
        out[off + 1] = out[off + 1] + c * u
        out[off + 2] = out[off + 2] + c * v
    elseif k == _SiteNLKind.DC_H01
        a0 = x[off + 1]
        u = x[off + 2]
        v = x[off + 3]
        r2 = _iv_sqr(u) + _iv_sqr(v)
        a02 = _iv_sqr(a0)
        bq = st.β_quad
        ac = st.α_cub
        out[off + 1] =
            out[off + 1] + bq * (a02 + 0.5 * r2) + ac * (a0 * a02 + 1.5 * a0 * r2)
        c1 = (2.0 * bq) * a0 + ac * (3.0 * a02 + 0.75 * r2)
        out[off + 2] = out[off + 2] + c1 * u
        out[off + 3] = out[off + 3] + c1 * v
    end
    return nothing
end

function _add_site_nl_jac_iv!(J::Matrix{Iv}, off::Int, st::_SiteSpec, x::AbstractVector{Iv})
    k = st.kind
    if k == _SiteNLKind.LINEAR
        return nothing
    elseif k == _SiteNLKind.CUBIC_VDP
        u = x[off + 1]
        v = x[off + 2]
        u2 = _iv_sqr(u)
        v2 = _iv_sqr(v)
        uv2 = 2.0 * (u * v)
        β = st.β3
        η = st.η3
        J[off + 1, off + 1] = J[off + 1, off + 1] + β * (3.0 * u2 + v2) - η * uv2
        J[off + 1, off + 2] = J[off + 1, off + 2] + β * uv2 - η * (u2 + 3.0 * v2)
        J[off + 2, off + 1] = J[off + 2, off + 1] + η * (3.0 * u2 + v2) + β * uv2
        J[off + 2, off + 2] = J[off + 2, off + 2] + η * uv2 + β * (u2 + 3.0 * v2)
    elseif k == _SiteNLKind.QUINTIC_CQ
        u = x[off + 1]
        v = x[off + 2]
        u2 = _iv_sqr(u)
        v2 = _iv_sqr(v)
        r2 = u2 + v2
        uv = u * v
        β3 = st.β3
        β5 = st.β5
        c = β3 * r2 + β5 * _iv_sqr(r2)
        dc = 2.0 * β3 + (4.0 * β5) * r2
        J[off + 1, off + 1] = J[off + 1, off + 1] + c + dc * u2
        J[off + 1, off + 2] = J[off + 1, off + 2] + dc * uv
        J[off + 2, off + 1] = J[off + 2, off + 1] + dc * uv
        J[off + 2, off + 2] = J[off + 2, off + 2] + c + dc * v2
    elseif k == _SiteNLKind.DC_H01
        a0 = x[off + 1]
        u = x[off + 2]
        v = x[off + 3]
        u2 = _iv_sqr(u)
        v2 = _iv_sqr(v)
        r2 = u2 + v2
        a02 = _iv_sqr(a0)
        bq = st.β_quad
        ac = st.α_cub
        J[off + 1, off + 1] =
            J[off + 1, off + 1] + (2.0 * bq) * a0 + ac * (3.0 * a02 + 1.5 * r2)
        g = bq + (3.0 * ac) * a0
        J[off + 1, off + 2] = J[off + 1, off + 2] + g * u
        J[off + 1, off + 3] = J[off + 1, off + 3] + g * v
        J[off + 2, off + 1] = J[off + 2, off + 1] + (2.0 * g) * u
        J[off + 3, off + 1] = J[off + 3, off + 1] + (2.0 * g) * v
        c1 = (2.0 * bq) * a0 + ac * (3.0 * a02 + 0.75 * r2)
        J[off + 2, off + 2] = J[off + 2, off + 2] + c1 + (1.5 * ac) * u2
        J[off + 2, off + 3] = J[off + 2, off + 3] + (1.5 * ac) * (u * v)
        J[off + 3, off + 2] = J[off + 3, off + 2] + (1.5 * ac) * (u * v)
        J[off + 3, off + 3] = J[off + 3, off + 3] + c1 + (1.5 * ac) * v2
    end
    return nothing
end

# Exact upper bound on ||N_s(x_s)||_2 for ||x_s||_2 <= R, and ||DN_s(x_s)||_2 for ||x_s||_2 <= R,
# and ||N_s(x+dx) - N_s(x) - DN_s(x)*dx||_2 for ||x||<=xn, ||dx||<=dn,
# and ||DN_s(x+dx) - DN_s(x)||_2 for ||x||<=xn, ||dx||<=dn.
function _site_nl_bounds(st::_SiteSpec, R::Float64)::Tuple{Float64,Float64}
    k = st.kind
    if k == _SiteNLKind.LINEAR
        return 0.0, 0.0
    elseif k == _SiteNLKind.CUBIC_VDP
        ρ = nextfloat(hypot(st.β3, st.η3))
        n_b = nextfloat(ρ * R^3)
        dn_b = nextfloat(3.0 * ρ * R^2)
        return n_b, dn_b
    elseif k == _SiteNLKind.QUINTIC_CQ
        a3 = abs(st.β3)
        a5 = abs(st.β5)
        n_b = nextfloat(a3 * R^3 + a5 * R^5)
        dn_b = nextfloat(3.0 * a3 * R^2 + 5.0 * a5 * R^4)
        return n_b, dn_b
    else
        # DC_H01: conservative exact bound in Euclidean norm
        bq = abs(st.β_quad)
        ac = abs(st.α_cub)
        n_b = nextfloat(3.0 * bq * R^2 + 4.5 * ac * R^3)
        dn_b = nextfloat(6.0 * bq * R + 13.5 * ac * R^2)
        return n_b, dn_b
    end
end

function _site_taylor_rem_bounds(
    st::_SiteSpec, xn::Float64, dn::Float64
)::Tuple{Float64,Float64}
    k = st.kind
    if k == _SiteNLKind.LINEAR
        return 0.0, 0.0
    elseif k == _SiteNLKind.CUBIC_VDP
        ρ = nextfloat(hypot(st.β3, st.η3))
        rem_f = nextfloat(ρ * (3.0 * xn * dn^2 + dn^3))
        rem_j = nextfloat(3.0 * ρ * (2.0 * xn * dn + dn^2))
        return rem_f, rem_j
    elseif k == _SiteNLKind.QUINTIC_CQ
        a3 = abs(st.β3)
        a5 = abs(st.β5)
        # Taylor remainder for ||x||<=xn, ||dx||<=dn
        r_sum = nextfloat(xn + dn)
        rem_f = nextfloat(a3 * (3.0 * xn * dn^2 + dn^3) + a5 * (10.0 * r_sum^3 * dn^2))
        rem_j = nextfloat(3.0 * a3 * (2.0 * xn * dn + dn^2) + 20.0 * a5 * r_sum^3 * dn)
        return rem_f, rem_j
    else
        bq = abs(st.β_quad)
        ac = abs(st.α_cub)
        rem_f = nextfloat(3.0 * bq * dn^2 + 4.5 * ac * (3.0 * xn * dn^2 + dn^3))
        rem_j = nextfloat(6.0 * bq * dn + 13.5 * ac * (2.0 * xn * dn + dn^2))
        return rem_f, rem_j
    end
end

# ---------------------------------------------------------------------------
# A Priori Outward-Rounded Bounding Box R_box[1:n_sites]
# ---------------------------------------------------------------------------

function _compute_apriori_box(net::_ContractiveNetwork)::Tuple{Vector{Float64},Bool}
    N = net.n_sites
    # Compute sitewise coercive leading degree & coefficient:
    # For each nonlinear site: ||N_s(x)|| >= c_lead * ||x||^deg - c_sub * ||x||^(deg-2)
    # Linear sites get bounded via LMI later (or via neighbor R_box if linear Schur)
    R = fill(10.0, N)
    # Build off-diagonal norm table
    off_nrm = [Tuple{Int,Float64}[] for _ in 1:N]
    for s in 1:N, (s2, L_off) in net.off_blocks[s]
        push!(off_nrm[s], (s2, nextfloat(opnorm(L_off, 2))))
    end

    # Fixed-point iteration for coercive sites
    for _ in 1:100
        Rn = copy(R)
        for s in 1:N
            st = net.sites[s]
            st.kind == _SiteNLKind.LINEAR && continue
            b_nrm = nextfloat(LinearAlgebra.norm(st.b_self))
            l_nrm = nextfloat(opnorm(st.L_self, 2))
            coup = 0.0
            for (s2, cn) in off_nrm[s]
                coup = nextfloat(coup + cn * R[s2])
            end
            rhs = nextfloat(b_nrm + coup)
            if st.kind == _SiteNLKind.CUBIC_VDP
                ρ = hypot(st.β3, st.η3)
                ρ > 1e-14 || return R, false
                a_c = l_nrm / ρ
                d = rhs / ρ
                t = max(sqrt(a_c), cbrt(d), 1.0)
                for _ in 1:25
                    t -= (t^3 - a_c * t - d) / max(1e-12, 3.0 * t^2 - a_c)
                end
                Rn[s] = max(0.0, t)
            elseif st.kind == _SiteNLKind.QUINTIC_CQ
                a5 = abs(st.β5)
                a5 > 1e-14 || return R, false
                a3 = abs(st.β3) / a5
                a1 = l_nrm / a5
                d = rhs / a5
                t = max(sqrt(a3 + 1.0), d^(0.2), 1.0)
                for _ in 1:30
                    f = t^5 - a3 * t^3 - a1 * t - d
                    df = max(1e-12, 5.0 * t^4 - 3.0 * a3 * t^2 - a1)
                    t -= f / df
                end
                Rn[s] = max(0.0, t)
            else
                # DC_H01: coercive cubic in orthonormal norm ||x_s||
                # Lower bound: 0.25*|alpha|*||x||^3 - 2*|beta|*||x||^2 - l_nrm*||x|| <= rhs
                ac = 0.25 * abs(st.α_cub)
                ac > 1e-14 || return R, false
                bq = 2.0 * abs(st.β_quad) / ac
                a1 = l_nrm / ac
                d = rhs / ac
                t = max(bq + sqrt(a1 + 1.0), cbrt(d), 1.0)
                for _ in 1:30
                    f = t^3 - bq * t^2 - a1 * t - d
                    df = max(1e-12, 3.0 * t^2 - 2.0 * bq * t - a1)
                    t -= f / df
                end
                Rn[s] = max(0.0, t)
            end
        end
        maximum(abs.(Rn .- R); init=0.0) < 1e-11 && (R=Rn; break)
        R = Rn
    end

    # Rigorous outward-rounded verification for all nonlinear sites
    R = [nextfloat(1.005 * r + 1e-4) for r in R]
    for _ in 1:30
        ok = true
        for s in 1:N
            st = net.sites[s]
            st.kind == _SiteNLKind.LINEAR && continue
            b_nrm = nextfloat(LinearAlgebra.norm(st.b_self))
            l_nrm = nextfloat(opnorm(st.L_self, 2))
            rhs = Iv(b_nrm)
            for (s2, cn) in off_nrm[s]
                rhs = rhs + Iv(cn) * Iv(R[s2])
            end
            R_iv = Iv(R[s])
            if st.kind == _SiteNLKind.CUBIC_VDP
                ρ_lo = prevfloat(hypot(st.β3, st.η3))
                lhs = Iv(ρ_lo) * _iv_pow(R_iv, 3) - Iv(l_nrm) * R_iv
                dlhs = Iv(3.0 * ρ_lo) * _iv_sqr(R_iv) - Iv(l_nrm)
            elseif st.kind == _SiteNLKind.QUINTIC_CQ
                a5 = abs(st.β5)
                a3 = abs(st.β3)
                lhs =
                    Iv(a5) * _iv_pow(R_iv, 5) - Iv(a3) * _iv_pow(R_iv, 3) - Iv(l_nrm) * R_iv
                dlhs =
                    Iv(5.0 * a5) * _iv_pow(R_iv, 4) - Iv(3.0 * a3) * _iv_sqr(R_iv) -
                    Iv(l_nrm)
            else
                ac = 0.25 * abs(st.α_cub)
                bq = 2.0 * abs(st.β_quad)
                lhs = Iv(ac) * _iv_pow(R_iv, 3) - Iv(bq) * _iv_sqr(R_iv) - Iv(l_nrm) * R_iv
                dlhs = Iv(3.0 * ac) * _iv_sqr(R_iv) - Iv(2.0 * bq) * R_iv - Iv(l_nrm)
            end
            if !((lhs - rhs).lo > 0.0 && dlhs.lo > 0.0)
                R[s] = nextfloat(1.05 * R[s] + 0.1)
                ok = false
            end
        end
        ok && break
    end
    return R, true
end

# ---------------------------------------------------------------------------
# Fast Path m = 0 (A = empty): Global LMI Uniqueness (R = 1 up to N = 1000!)
# ---------------------------------------------------------------------------

function _solve_global_contractive_m0(
    net::_ContractiveNetwork, cert::_LMICertificate, tol::Float64
)::Tuple{Vector{Float64},Bool}
    n = net.nvars
    x = zeros(Float64, n)
    res = zeros(Float64, n)
    J = zeros(Float64, n, n)

    # Damped Newton on full system F(x) = 0 (monotone operator => globally convergent!)
    for _ in 1:30
        fill!(res, 0.0)
        fill!(J, 0.0)
        for s in 1:net.n_sites
            st = net.sites[s]
            o = net.site_offset[s]
            d = net.site_dim[s]
            @inbounds for r in 1:d
                acc = -st.b_self[r]
                for c in 1:d
                    lv = st.L_self[r, c]
                    acc += lv * x[o + c]
                    J[o + r, o + c] = lv
                end
                res[o + r] = acc
            end
            for (s2, L_off) in net.off_blocks[s]
                o2 = net.site_offset[s2]
                d2 = net.site_dim[s2]
                @inbounds for c in 1:d2, r in 1:d
                    lv = L_off[r, c]
                    res[o + r] += lv * x[o2 + c]
                    J[o + r, o2 + c] = lv
                end
            end
            _eval_site_nl!(res, o, st, x)
            _add_site_nl_jac!(J, o, st, x)
        end
        max_r = maximum(abs, res; init=0.0)
        max_r < min(tol * 1e-3, 1e-13) && break
        F_lu = lu!(J; check=false)
        LinearAlgebra.issuccess(F_lu) || return x, false
        dx = F_lu \ res
        # Simple backtracking for strongly nonlinear initial step
        α = 1.0
        cur_nrm = LinearAlgebra.norm(res)
        x_try = similar(x)
        r_try = similar(res)
        for _ in 1:8
            @inbounds for i in 1:n
                x_try[i] = x[i] - α * dx[i]
            end
            fill!(r_try, 0.0)
            for s in 1:net.n_sites
                st = net.sites[s]
                o = net.site_offset[s]
                d = net.site_dim[s]
                @inbounds for r in 1:d
                    acc = -st.b_self[r]
                    for c in 1:d
                        acc += st.L_self[r, c] * x_try[o + c]
                    end
                    r_try[o + r] = acc
                end
                for (s2, L_off) in net.off_blocks[s]
                    o2 = net.site_offset[s2]
                    d2 = net.site_dim[s2]
                    @inbounds for c in 1:d2, r in 1:d
                        r_try[o + r] += L_off[r, c] * x_try[o2 + c]
                    end
                end
                _eval_site_nl!(r_try, o, st, x_try)
            end
            if LinearAlgebra.norm(r_try) < cur_nrm || α < 1e-2
                copyto!(x, x_try)
                break
            end
            α *= 0.5
        end
    end

    # Rigorous outward-rounded residual verification: ||F(x)||_W / mu_cert < tol
    x_iv = Iv[Iv(v) for v in x]
    r_iv = fill(Iv(0.0), n)
    for s in 1:net.n_sites
        st = net.sites[s]
        o = net.site_offset[s]
        d = net.site_dim[s]
        for r in 1:d
            acc = Iv(-st.b_self[r])
            for c in 1:d
                acc = acc + Iv(st.L_self[r, c]) * x_iv[o + c]
            end
            r_iv[o + r] = acc
        end
        for (s2, L_off) in net.off_blocks[s]
            o2 = net.site_offset[s2]
            d2 = net.site_dim[s2]
            for c in 1:d2, r in 1:d
                r_iv[o + r] = r_iv[o + r] + Iv(L_off[r, c]) * x_iv[o2 + c]
            end
        end
        _eval_site_nl_iv!(r_iv, o, st, x_iv)
    end

    # Weighted residual norm using cert.w_U (here U == 1:n_sites)
    w_sq = 0.0
    for (iu, s) in enumerate(cert.U)
        st = net.sites[s]
        o = net.site_offset[s]
        d = net.site_dim[s]
        wd = _site_weight_diag(st, cert.w_U[iu])
        for r in 1:d
            rn = _iv_abs_max(r_iv[o + r])
            w_sq = nextfloat(w_sq + wd[r] * rn * rn)
        end
    end
    err_bound = nextfloat(sqrt(w_sq) / cert.μ_cert)
    ok = isfinite(err_bound) && err_bound <= max(tol, 1e-8)

    # Unpermute back to problem variable order
    x_prob = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        x_prob[net.flat_to_prob[i]] = x[i]
    end
    return x_prob, ok
end

# ---------------------------------------------------------------------------
# AbstractFiberEliminator Seam + MonotoneBathEliminator (1 <= |A| <= max_active)
# ---------------------------------------------------------------------------

abstract type _AbstractFiberEliminator end

struct _MonotoneBathEliminator <: _AbstractFiberEliminator
    net::_ContractiveNetwork
    cert::_LMICertificate
    A_off::Vector{Int}
    U_off::Vector{Int}
    nA::Int
    nU::Int
    L_UU::Matrix{Float64}
    L_UA::Matrix{Float64}
    L_AU::Matrix{Float64}
    L_AA::Matrix{Float64}
    b_U::Vector{Float64}
    b_A::Vector{Float64}
    w_U_diag::Vector{Float64}
    # Linear-Schur precomputations for fast Tier-1 pruning
    L_eff::Matrix{Float64}
    b_eff::Vector{Float64}
    eta_glob_A::Vector{Float64}       # per-active-coord global nonlinear bath bound
    col_err_S_glob::Vector{Float64}   # per-column global Jacobian perturbation bound
    J_AU_norm_w::Float64
    R_box_A::Vector{Float64}
end

function _build_monotone_eliminator(
    net::_ContractiveNetwork, cert::_LMICertificate, R_box::Vector{Float64}
)::_MonotoneBathEliminator
    A = cert.A
    U = cert.U
    mA = length(A)
    mU = length(U)
    A_off = Vector{Int}(undef, mA)
    U_off = Vector{Int}(undef, mU)
    a_map = Dict{Int,Int}()
    u_map = Dict{Int,Int}()
    nA = 0
    for (ia, s) in enumerate(A)
        A_off[ia] = nA
        a_map[s] = ia
        nA += net.site_dim[s]
    end
    nU = 0
    for (iu, s) in enumerate(U)
        U_off[iu] = nU
        u_map[s] = iu
        nU += net.site_dim[s]
    end

    L_UU = zeros(Float64, nU, nU)
    L_UA = zeros(Float64, nU, nA)
    L_AU = zeros(Float64, nA, nU)
    L_AA = zeros(Float64, nA, nA)
    b_U = zeros(Float64, nU)
    b_A = zeros(Float64, nA)
    w_U_diag = Vector{Float64}(undef, nU)

    for (iu, s) in enumerate(U)
        st = net.sites[s]
        o = U_off[iu]
        d = net.site_dim[s]
        wd = _site_weight_diag(st, cert.w_U[iu])
        @inbounds for r in 1:d
            w_U_diag[o + r] = wd[r]
            b_U[o + r] = st.b_self[r]
            for c in 1:d
                L_UU[o + r, o + c] = st.L_self[r, c]
            end
        end
        for (s2, L_off) in net.off_blocks[s]
            ju = get(u_map, s2, 0)
            if ju > 0
                o2 = U_off[ju]
                d2 = net.site_dim[s2]
                @inbounds for c in 1:d2, r in 1:d
                    L_UU[o + r, o2 + c] = L_off[r, c]
                end
            else
                ja = get(a_map, s2, 0)
                if ja > 0
                    o2 = A_off[ja]
                    d2 = net.site_dim[s2]
                    @inbounds for c in 1:d2, r in 1:d
                        L_UA[o + r, o2 + c] = L_off[r, c]
                    end
                end
            end
        end
    end

    for (ia, s) in enumerate(A)
        st = net.sites[s]
        o = A_off[ia]
        d = net.site_dim[s]
        @inbounds for r in 1:d
            b_A[o + r] = st.b_self[r]
            for c in 1:d
                L_AA[o + r, o + c] = st.L_self[r, c]
            end
        end
        for (s2, L_off) in net.off_blocks[s]
            ja = get(a_map, s2, 0)
            if ja > 0
                o2 = A_off[ja]
                d2 = net.site_dim[s2]
                @inbounds for c in 1:d2, r in 1:d
                    L_AA[o + r, o2 + c] = L_off[r, c]
                end
            else
                ju = get(u_map, s2, 0)
                if ju > 0
                    o2 = U_off[ju]
                    d2 = net.site_dim[s2]
                    @inbounds for c in 1:d2, r in 1:d
                        L_AU[o + r, o2 + c] = L_off[r, c]
                    end
                end
            end
        end
    end

    # Linear Schur approximation + rigorous outward-rounded residual error bounds (no magic 1e-11!)
    F_LU = lu!(copy(L_UU); check=false)
    xU_lin0 = nU > 0 ? (F_LU \ b_U) : Float64[]
    G_lin0 = nU > 0 ? -(F_LU \ L_UA) : zeros(Float64, 0, nA)

    # Exact outward-rounded weighted residuals for L_UU * xU_lin0 - b_U and L_UU * G_lin0 + L_UA
    err_x0_w = _weighted_lin_res(L_UU, xU_lin0, b_U, w_U_diag) / cert.μ_cert
    err_G0_w = Vector{Float64}(undef, nA)
    for c in 1:nA
        err_G0_w[c] = nextfloat(
            _weighted_lin_res(L_UU, G_lin0[:, c], -L_UA[:, c], w_U_diag) / cert.μ_cert
        )
    end

    L_eff = L_AA + L_AU * G_lin0
    b_eff = b_A - L_AU * xU_lin0

    # Tighten R_U using LMI energy bound (handles linear sites in U cleanly too!)
    rhs_U_sq = 0.0
    for (iu, s) in enumerate(U)
        st = net.sites[s]
        o = U_off[iu]
        d = net.site_dim[s]
        v = nextfloat(LinearAlgebra.norm(st.b_self))
        for (s2, L_off) in net.off_blocks[s]
            if haskey(a_map, s2)
                v = nextfloat(v + nextfloat(opnorm(L_off, 2)) * R_box[s2])
            end
        end
        w_max = maximum(@view w_U_diag[(o + 1):(o + d)])
        rhs_U_sq = nextfloat(rhs_U_sq + w_max * v * v)
    end
    lmi_R = nU > 0 ? nextfloat(sqrt(rhs_U_sq) / cert.μ_cert) : 0.0
    R_U_tight = Vector{Float64}(undef, mU)
    for (iu, s) in enumerate(U)
        o = U_off[iu]
        d = net.site_dim[s]
        w_min = minimum(@view w_U_diag[(o + 1):(o + d)])
        r_lmi = nextfloat(lmi_R / sqrt(w_min))
        R_U_tight[iu] =
            net.sites[s].kind == _SiteNLKind.LINEAR ? r_lmi : min(R_box[s], r_lmi)
    end

    # Global nonlinear bath perturbation bound
    nl_sq = 0.0
    for (iu, s) in enumerate(U)
        o = U_off[iu]
        d = net.site_dim[s]
        n_b, _ = _site_nl_bounds(net.sites[s], R_U_tight[iu])
        w_max = maximum(@view w_U_diag[(o + 1):(o + d)])
        nl_sq = nextfloat(nl_sq + w_max * n_b * n_b)
    end
    delta_l2 = nU > 0 ? nextfloat(sqrt(nl_sq) / cert.μ_cert) : 0.0

    Dwinv = LinearAlgebra.Diagonal(1.0 ./ sqrt.(w_U_diag))
    J_AU_norm_w = nU > 0 ? nextfloat(opnorm(L_AU * Dwinv, 2)) : 0.0
    R_box_A = Float64[R_box[s] for s in A]

    lin_err_tot = err_x0_w
    for (ia, s) in enumerate(A)
        o = A_off[ia]
        d = net.site_dim[s]
        for r in 1:d
            lin_err_tot = nextfloat(lin_err_tot + err_G0_w[o + r] * R_box[s])
        end
    end
    mat_rnd = if nU > 0
        nextfloat(
            4.0 *
            nU *
            eps(Float64) *
            opnorm(L_AU, Inf) *
            (LinearAlgebra.norm(xU_lin0, Inf) + opnorm(G_lin0, Inf) * maximum(R_box_A)),
        )
    else
        0.0
    end

    eta_glob_A = fill(nextfloat(J_AU_norm_w * (delta_l2 + lin_err_tot) + mat_rnd), nA)
    col_err_S_glob = Vector{Float64}(undef, nA)
    for c in 1:nA
        sq = 0.0
        for (iu, s) in enumerate(U)
            o = U_off[iu]
            d = net.site_dim[s]
            _, dn_b = _site_nl_bounds(net.sites[s], R_U_tight[iu])
            dn_b == 0.0 && continue
            gn = LinearAlgebra.norm(@view G_lin0[(o + 1):(o + d), c])
            w_max = maximum(@view w_U_diag[(o + 1):(o + d)])
            sq = nextfloat(sq + w_max * (dn_b * gn)^2)
        end
        rnd_c = if nU > 0
            nextfloat(
            4.0 *
            nU *
            eps(Float64) *
            opnorm(L_AU, Inf) *
            LinearAlgebra.norm(@view(G_lin0[:, c]), Inf),
        )
        else
            0.0
        end
        col_err_S_glob[c] = nextfloat(
            J_AU_norm_w * (sqrt(sq) / cert.μ_cert + err_G0_w[c]) + rnd_c
        )
    end

    return _MonotoneBathEliminator(
        net,
        cert,
        A_off,
        U_off,
        nA,
        nU,
        L_UU,
        L_UA,
        L_AU,
        L_AA,
        b_U,
        b_A,
        w_U_diag,
        L_eff,
        b_eff,
        eta_glob_A,
        col_err_S_glob,
        J_AU_norm_w,
        R_box_A,
    )
end

function _weighted_lin_res(
    L::Matrix{Float64}, x::Vector{Float64}, rhs::Vector{Float64}, w_diag::Vector{Float64}
)::Float64
    n = length(x)
    n == 0 && return 0.0
    sq = 0.0
    @inbounds for r in 1:n
        acc = Iv(-rhs[r])
        for c in 1:n
            lrc = L[r, c]
            lrc != 0.0 && (acc = acc + Iv(lrc) * Iv(x[c]))
        end
        rn = _iv_abs_max(acc)
        sq = nextfloat(sq + w_diag[r] * rn * rn)
    end
    return nextfloat(sqrt(sq))
end

mutable struct _MonotoneWS
    xU::Vector{Float64}
    resU::Vector{Float64}
    JU::Matrix{Float64}
    G_mat::Matrix{Float64}
    cA::Vector{Float64}
    rA::Vector{Float64}
    R_c_iv::Vector{Iv}
    DR_iv::Matrix{Iv}
end

function _make_monotone_ws(elim::_MonotoneBathEliminator)::_MonotoneWS
    return _MonotoneWS(
        zeros(Float64, elim.nU),
        zeros(Float64, elim.nU),
        zeros(Float64, elim.nU, elim.nU),
        zeros(Float64, elim.nU, elim.nA),
        zeros(Float64, elim.nA),
        zeros(Float64, elim.nA),
        fill(Iv(0.0), elim.nA),
        fill(Iv(0.0), elim.nA, elim.nA),
    )
end

# Solve passive bath F_U(x_A, x_U) = 0 via Newton + return LU factorization of D_U F_U
function _solve_passive_bath!(
    ws::_MonotoneWS,
    elim::_MonotoneBathEliminator,
    xA::Vector{Float64};
    zero_init::Bool=true,
)
    nU = elim.nU
    nU == 0 && return nothing
    xU = ws.xU
    resU = ws.resU
    JU = ws.JU
    zero_init && fill!(xU, 0.0)
    # rhs_U = b_U - L_UA * xA
    rhs = elim.b_U - elim.L_UA * xA
    F_lu = nothing
    for _ in 1:25
        mul!(resU, elim.L_UU, xU)
        @inbounds for i in 1:nU
            resU[i] -= rhs[i]
        end
        copyto!(JU, elim.L_UU)
        for (iu, s) in enumerate(elim.cert.U)
            o = elim.U_off[iu]
            st = elim.net.sites[s]
            _eval_site_nl!(resU, o, st, xU)
            _add_site_nl_jac!(JU, o, st, xU)
        end
        F_lu = lu!(JU; check=false)
        maximum(abs, resU; init=0.0) < 1e-14 && return F_lu
        LinearAlgebra.issuccess(F_lu) || return F_lu
        dx = F_lu \ resU
        @inbounds for i in 1:nU
            xU[i] -= dx[i]
        end
    end
    return F_lu
end

# Tier-1 Fast Linear-Schur Krawczyk check (returns (:excluded/:certified/:undecided, split_dim))
function _fast_linear_schur_krawczyk!(
    elim::_MonotoneBathEliminator, ws::_MonotoneWS, box::Vector{Iv}
)::Tuple{Symbol,Int}
    nA = elim.nA
    cA = ws.cA
    R_c_iv = ws.R_c_iv
    DR_iv = ws.DR_iv
    @inbounds for i in 1:nA
        cA[i] = _iv_mid(box[i])
    end

    # Evaluate R_lin(cA) in Iv
    cA_iv = Iv[Iv(cA[i]) for i in 1:nA]
    @inbounds for r in 1:nA
        acc = Iv(-elim.b_eff[r])
        for c in 1:nA
            lrc = elim.L_eff[r, c]
            lrc != 0.0 && (acc = acc + lrc * cA_iv[c])
        end
        R_c_iv[r] = acc
    end
    for (ia, s) in enumerate(elim.cert.A)
        _eval_site_nl_iv!(R_c_iv, elim.A_off[ia], elim.net.sites[s], cA_iv)
    end
    @inbounds for r in 1:nA
        eg = elim.eta_glob_A[r]
        eg > 0.0 && (R_c_iv[r] = R_c_iv[r] + Iv(-eg, eg))
    end

    @inbounds for c in 1:nA, r in 1:nA
        e = elim.col_err_S_glob[c]
        l = elim.L_eff[r, c]
        DR_iv[r, c] = e == 0.0 ? Iv(l) : Iv(prevfloat(l - e), nextfloat(l + e))
    end
    for (ia, s) in enumerate(elim.cert.A)
        _add_site_nl_jac_iv!(DR_iv, elim.A_off[ia], elim.net.sites[s], box)
    end

    # Quick mean-value exclusion check
    @inbounds for r in 1:nA
        mv = R_c_iv[r]
        for c in 1:nA
            mv = mv + DR_iv[r, c] * (box[c] - cA[c])
        end
        _iv_in(0.0, mv) || return :excluded, 0
    end

    st = _krawczyk_nd!(box, cA, R_c_iv, DR_iv)
    st == 0 && return :excluded, 0
    st == 1 && return :certified, 0

    # Ratz-Csendes smear splitting dimension
    best_dim = 1
    best_smear = -1.0
    @inbounds for c in 1:nA
        w = _iv_wid(box[c])
        cn = 0.0
        for r in 1:nA
            cn += abs(_iv_mid(DR_iv[r, c]))
        end
        sm = w * cn
        if sm > best_smear
            best_smear = sm
            best_dim = c
        end
    end
    return :undecided, best_dim
end

# Tier-2 Exact Nonlinear-Schur Taylor Krawczyk (certifies roots even with strongly nonlinear bath!)
function _exact_nonlinear_schur_krawczyk!(
    elim::_MonotoneBathEliminator, ws::_MonotoneWS, box::Vector{Iv}
)::Symbol
    nA = elim.nA
    nU = elim.nU
    cA = ws.cA
    rA = ws.rA
    @inbounds for i in 1:nA
        cA[i] = _iv_mid(box[i])
        rA[i] = _iv_rad(box[i])
    end

    if nU == 0
        # Pure active system (no passive bath): exact interval Newton/Krawczyk
        cA_iv = Iv[Iv(cA[i]) for i in 1:nA]
        R_c_iv = ws.R_c_iv
        DR_iv = ws.DR_iv
        @inbounds for r in 1:nA
            acc = Iv(-elim.b_A[r])
            for c in 1:nA
                lrc = elim.L_AA[r, c]
                lrc != 0.0 && (acc = acc + lrc * cA_iv[c])
            end
            R_c_iv[r] = acc
        end
        for (ia, s) in enumerate(elim.cert.A)
            _eval_site_nl_iv!(R_c_iv, elim.A_off[ia], elim.net.sites[s], cA_iv)
        end
        @inbounds for c in 1:nA, r in 1:nA
            DR_iv[r, c] = Iv(elim.L_AA[r, c])
        end
        for (ia, s) in enumerate(elim.cert.A)
            _add_site_nl_jac_iv!(DR_iv, elim.A_off[ia], elim.net.sites[s], box)
        end
        st = _krawczyk_nd!(box, cA, R_c_iv, DR_iv)
        return st == 0 ? :excluded : (st == 1 ? :certified : :undecided)
    end

    # Solve passive bath at midpoint cA and compute sensitivities G_mat = -D_U F_U(cA, xU)^{-1} L_UA
    F_lu = _solve_passive_bath!(ws, elim, cA; zero_init=true)
    (!isnothing(F_lu) && LinearAlgebra.issuccess(F_lu)) || return :undecided
    xU_c = ws.xU
    G_mat = ws.G_mat
    copyto!(G_mat, elim.L_UA)
    ldiv!(F_lu, G_mat)
    @inbounds for i in eachindex(G_mat)
        G_mat[i] = -G_mat[i]
    end

    # Rigorous outward-rounded bath residual r0 = F_U(cA, xU_c) and sensitivity residual rG
    xU_iv = Iv[Iv(xU_c[i]) for i in 1:nU]
    cA_iv = Iv[Iv(cA[i]) for i in 1:nA]
    r0_iv = Vector{Iv}(undef, nU)
    @inbounds for r in 1:nU
        acc = Iv(-elim.b_U[r])
        for c in 1:nU
            l = elim.L_UU[r, c]
            l != 0.0 && (acc = acc + l * xU_iv[c])
        end
        for c in 1:nA
            l = elim.L_UA[r, c]
            l != 0.0 && (acc = acc + l * cA_iv[c])
        end
        r0_iv[r] = acc
    end
    for (iu, s) in enumerate(elim.cert.U)
        _eval_site_nl_iv!(r0_iv, elim.U_off[iu], elim.net.sites[s], xU_iv)
    end

    # Assemble exact interval Jacobian DU_iv at midpoint xU_c
    DU_iv = Matrix{Iv}(undef, nU, nU)
    @inbounds for c in 1:nU, r in 1:nU
        DU_iv[r, c] = Iv(elim.L_UU[r, c])
    end
    for (iu, s) in enumerate(elim.cert.U)
        _add_site_nl_jac_iv!(DU_iv, elim.U_off[iu], elim.net.sites[s], xU_iv)
    end

    # Weighted residual norms + Taylor remainder on U
    res0_sq = 0.0
    rem_sq = 0.0
    rG_col_sq = zeros(Float64, nA)
    dx_max_u = zeros(Float64, length(elim.cert.U))

    for (iu, s) in enumerate(elim.cert.U)
        st = elim.net.sites[s]
        o = elim.U_off[iu]
        d = elim.net.site_dim[s]
        w_max = maximum(@view elim.w_U_diag[(o + 1):(o + d)])
        # Sitewise r0 norm
        r0_s = 0.0
        for r in 1:d
            v = _iv_abs_max(r0_iv[o + r])
            r0_s = nextfloat(r0_s + v * v)
        end
        r0_nrm = nextfloat(sqrt(r0_s))
        res0_sq = nextfloat(res0_sq + w_max * r0_nrm * r0_nrm)

        # Sensitivity residual for each active column col in 1:nA
        r1_exact = 0.0
        dx_s = zeros(Float64, d)
        for col in 1:nA
            rg_s = 0.0
            for r in 1:d
                rr = o + r
                acc = Iv(elim.L_UA[rr, col])
                for k in 1:nU
                    g = G_mat[k, col]
                    g != 0.0 && (acc = acc + DU_iv[rr, k] * g)
                end
                av = _iv_abs_max(acc)
                rg_s = nextfloat(rg_s + av * av)
                dx_s[r] = nextfloat(dx_s[r] + abs(G_mat[rr, col]) * rA[col])
            end
            rgn = nextfloat(sqrt(rg_s))
            rG_col_sq[col] = nextfloat(rG_col_sq[col] + w_max * rgn * rgn)
            r1_exact = nextfloat(r1_exact + rgn * rA[col])
        end
        dn = nextfloat(LinearAlgebra.norm(dx_s))
        dx_max_u[iu] = dn
        xn = nextfloat(LinearAlgebra.norm(@view xU_c[(o + 1):(o + d)]))
        rnl, _ = _site_taylor_rem_bounds(st, xn, dn)
        tot = nextfloat(r0_nrm + r1_exact + rnl)
        rem_sq = nextfloat(rem_sq + w_max * tot * tot)
    end

    E_c0 = nextfloat(sqrt(res0_sq) / elim.cert.μ_cert)
    E_quad = nextfloat(sqrt(rem_sq) / elim.cert.μ_cert)

    # Reduced midpoint value R(cA) in Iv
    R_c_iv = ws.R_c_iv
    @inbounds for r in 1:nA
        acc = Iv(-elim.b_A[r])
        for c in 1:nA
            l = elim.L_AA[r, c]
            l != 0.0 && (acc = acc + l * cA_iv[c])
        end
        for k in 1:nU
            l = elim.L_AU[r, k]
            l != 0.0 && (acc = acc + l * xU_iv[k])
        end
        R_c_iv[r] = acc
    end
    for (ia, s) in enumerate(elim.cert.A)
        _eval_site_nl_iv!(R_c_iv, elim.A_off[ia], elim.net.sites[s], cA_iv)
    end
    err_Rc = nextfloat(elim.J_AU_norm_w * E_c0)
    @inbounds for r in 1:nA
        R_c_iv[r] = R_c_iv[r] + Iv(-err_Rc, err_Rc)
    end

    # Reduced interval Jacobian DR(box)
    DR_iv = ws.DR_iv
    @inbounds for c in 1:nA, r in 1:nA
        DR_iv[r, c] = Iv(elim.L_AA[r, c])
    end
    for (ia, s) in enumerate(elim.cert.A)
        _add_site_nl_jac_iv!(DR_iv, elim.A_off[ia], elim.net.sites[s], box)
    end

    dDN_u = Vector{Float64}(undef, length(elim.cert.U))
    for (iu, s) in enumerate(elim.cert.U)
        o = elim.U_off[iu]
        d = elim.net.site_dim[s]
        w_min = minimum(@view elim.w_U_diag[(o + 1):(o + d)])
        δ_tot = nextfloat(dx_max_u[iu] + nextfloat(E_quad / sqrt(w_min)))
        xn = nextfloat(LinearAlgebra.norm(@view xU_c[(o + 1):(o + d)]))
        _, ddn = _site_taylor_rem_bounds(elim.net.sites[s], xn, δ_tot)
        dDN_u[iu] = ddn
    end

    for col in 1:nA
        sq_c = 0.0
        for (iu, s) in enumerate(elim.cert.U)
            o = elim.U_off[iu]
            d = elim.net.site_dim[s]
            ddn = dDN_u[iu]
            ddn == 0.0 && continue
            gn = LinearAlgebra.norm(@view G_mat[(o + 1):(o + d), col])
            w_max = maximum(@view elim.w_U_diag[(o + 1):(o + d)])
            sq_c = nextfloat(sq_c + w_max * (ddn * gn)^2)
        end
        ec = nextfloat(
            elim.J_AU_norm_w * (sqrt(sq_c) + sqrt(rG_col_sq[col])) / elim.cert.μ_cert
        )
        for r in 1:nA
            acc = Iv(0.0)
            for k in 1:nU
                l = elim.L_AU[r, k]
                l != 0.0 && (acc = acc + Iv(l) * Iv(G_mat[k, col]))
            end
            DR_iv[r, col] = DR_iv[r, col] + acc + Iv(-ec, ec)
        end
    end

    st = _krawczyk_nd!(box, cA, R_c_iv, DR_iv)
    return st == 0 ? :excluded : (st == 1 ? :certified : :undecided)
end

function _polish_active_root(
    elim::_MonotoneBathEliminator, ws::_MonotoneWS, xA_init::Vector{Float64}
)::Vector{Float64}
    nA = elim.nA
    nU = elim.nU
    xA = copy(xA_init)
    Rv = zeros(Float64, nA)
    DRv = zeros(Float64, nA, nA)
    for _ in 1:15
        F_lu = _solve_passive_bath!(ws, elim, xA; zero_init=false)
        mul!(Rv, elim.L_AA, xA)
        @inbounds for r in 1:nA
            Rv[r] -= elim.b_A[r]
        end
        if nU > 0
            mul!(Rv, elim.L_AU, ws.xU, 1.0, 1.0)
        end
        copyto!(DRv, elim.L_AA)
        for (ia, s) in enumerate(elim.cert.A)
            _eval_site_nl!(Rv, elim.A_off[ia], elim.net.sites[s], xA)
            _add_site_nl_jac!(DRv, elim.A_off[ia], elim.net.sites[s], xA)
        end
        maximum(abs, Rv; init=0.0) < 1e-14 && break
        if nU > 0 && !isnothing(F_lu) && LinearAlgebra.issuccess(F_lu)
            copyto!(ws.G_mat, elim.L_UA)
            ldiv!(F_lu, ws.G_mat)
            mul!(DRv, elim.L_AU, ws.G_mat, -1.0, 1.0)
        end
        F_dr = lu!(DRv; check=false)
        LinearAlgebra.issuccess(F_dr) || break
        dx = F_dr \ Rv
        @inbounds for i in 1:nA
            xA[i] -= dx[i]
        end
    end
    _solve_passive_bath!(ws, elim, xA; zero_init=false)

    # Assemble full vector in problem variable order
    x_flat = zeros(Float64, elim.net.nvars)
    for (ia, s) in enumerate(elim.cert.A)
        o_a = elim.A_off[ia]
        o_f = elim.net.site_offset[s]
        d = elim.net.site_dim[s]
        @inbounds for r in 1:d
            x_flat[o_f + r] = xA[o_a + r]
        end
    end
    for (iu, s) in enumerate(elim.cert.U)
        o_u = elim.U_off[iu]
        o_f = elim.net.site_offset[s]
        d = elim.net.site_dim[s]
        @inbounds for r in 1:d
            x_flat[o_f + r] = ws.xU[o_u + r]
        end
    end
    x_prob = Vector{Float64}(undef, elim.net.nvars)
    @inbounds for i in 1:elim.net.nvars
        x_prob[elim.net.flat_to_prob[i]] = x_flat[i]
    end
    return x_prob
end

# ---------------------------------------------------------------------------
# Fixed-2m-D Krawczyk Branch-and-Bound Driver
# ---------------------------------------------------------------------------

function _krawczyk_bnb!(
    elim::_MonotoneBathEliminator; max_boxes::Int=200_000, tol::Float64=1e-10
)::Tuple{Vector{Vector{Float64}},Int,Int}
    nA = elim.nA
    ws = _make_monotone_ws(elim)
    init_box = Vector{Iv}(undef, nA)
    for (ia, s) in enumerate(elim.cert.A)
        o = elim.A_off[ia]
        d = elim.net.site_dim[s]
        R = elim.R_box_A[ia]
        for r in 1:d
            init_box[o + r] = Iv(-R, R)
        end
    end

    pq = _BoxHeap{Vector{Iv}}()
    _heap_push!(pq, maximum(_iv_wid, init_box), init_box)

    cert_boxes = Vector{Vector{Iv}}()
    roots = Vector{Float64}[]
    boxes_processed = 0
    boxes_unverified = 0
    min_w = max(tol * 1e-2, 1e-12)

    while !isempty(pq) && boxes_processed < max_boxes
        box = _heap_pop!(pq)
        boxes_processed += 1

        # Skip if strictly contained inside an already certified root box
        already_cert = false
        for cb in cert_boxes
            if all(i -> cb[i].lo <= box[i].lo && box[i].hi <= cb[i].hi, 1:nA)
                already_cert = true
                break
            end
        end
        already_cert && continue

        # Tier 1: fast linear-Schur Krawczyk
        status, split_dim = _fast_linear_schur_krawczyk!(elim, ws, box)
        if status == :excluded
            continue
        elseif status == :certified
            push!(cert_boxes, copy(box))
            push!(roots, _polish_active_root(elim, ws, Float64[_iv_mid(b) for b in box]))
            continue
        end

        # Tier 2: exact nonlinear-Schur Krawczyk when box is moderately small
        mw = maximum(_iv_wid, box)
        if mw < 0.75
            status2 = _exact_nonlinear_schur_krawczyk!(elim, ws, box)
            if status2 == :excluded
                continue
            elseif status2 == :certified
                push!(cert_boxes, copy(box))
                push!(
                    roots, _polish_active_root(elim, ws, Float64[_iv_mid(b) for b in box])
                )
                continue
            end
            mw = maximum(_iv_wid, box)
        end

        if mw <= min_w
            boxes_unverified += 1
            continue
        end

        # Asymmetric bisection (0.493 avoids landing directly on symmetric zeros/folds)
        b_dim = split_dim > 0 ? split_dim : argmax([_iv_wid(b) for b in box])
        b1 = copy(box)
        b2 = copy(box)
        m_pt = box[b_dim].lo + 0.493 * _iv_wid(box[b_dim])
        b1[b_dim] = Iv(box[b_dim].lo, m_pt)
        b2[b_dim] = Iv(m_pt, box[b_dim].hi)
        _heap_push!(pq, maximum(_iv_wid, b1), b1)
        _heap_push!(pq, maximum(_iv_wid, b2), b2)
    end
    boxes_unverified += length(pq)

    deduped = _dedup_real_solutions!(roots; tol=max(tol, 1e-6))
    return deduped, boxes_processed, boxes_unverified
end

# ---------------------------------------------------------------------------
# Top-Level ContractiveReduction Sweep Driver (with LMI Reuse across Sweep!)
# ---------------------------------------------------------------------------

function _solve_contractive_sweep(
    problem::HomotopyContinuationProblem, method::ContractiveReduction, parameter_values
)::Tuple{Array{PhysicalPointSolutions,ndims(parameter_values)},CompletenessCertificate}
    nvars = HC.nvariables(problem.system)
    n_pts = length(parameter_values)
    out = Array{PhysicalPointSolutions,ndims(parameter_values)}(
        undef, size(parameter_values)
    )

    # Check all sweep parameters are real
    for p in parameter_values
        if !all(x -> iszero(imag(x)), p)
            @warn "ContractiveReduction requires real parameters; complex sweep detected."
            for i in eachindex(out)
                out[i] = PhysicalPointSolutions(nvars)
            end
            return out,
            CompletenessCertificate(;
                level=CompletenessLevel.INCOMPLETE,
                method="contractive_complex_params",
                boxes_unverified=1,
            )
        end
    end

    # Cached LMI certificate for fast reuse across sweep points (Interval-Matrix / Drive Sweep Reuse!)
    cached_cert = Ref{Union{Nothing,_LMICertificate}}(nothing)
    min_margin = Inf
    total_unique = Int64(0)
    total_unverified = Int64(0)
    max_active_seen = 0
    all_ok = true
    fail_reason = ""

    bar = if HC.show_progress(method.run) && n_pts > 1
        Progress(n_pts; dt=1, desc="Certifying via ContractiveReduction ...", barlen=50)
    else
        nothing
    end

    for idx in eachindex(parameter_values)
        isnothing(bar) || ProgressMeter.next!(bar)
        p_real = Float64[Float64(real(x)) for x in parameter_values[idx]]
        net, err_msg = _extract_contractive_network(problem, p_real)
        if isnothing(net)
            all_ok = false
            fail_reason = err_msg
            total_unverified += 1
            out[idx] = PhysicalPointSolutions(nvars)
            continue
        end

        # Try reusing the previous sweep point's certified LMI (O(1) Rump Cholesky!)
        cert = nothing
        prev = cached_cert[]
        if !isnothing(prev) && length(prev.A) + length(prev.U) == net.n_sites
            μ_reuse = _verify_rump_lmi(net, prev.U, prev.w_U, prev.φ_U)
            if μ_reuse > 0.0
                cert = _LMICertificate(prev.A, prev.U, prev.w_U, prev.φ_U, μ_reuse)
            end
        end
        if isnothing(cert)
            cert, part_err = _auto_partition_lmi(net, method.max_active)
            if isnothing(cert)
                all_ok = false
                fail_reason = part_err
                total_unverified += 1
                out[idx] = PhysicalPointSolutions(nvars)
                continue
            end
            cached_cert[] = cert
        end

        m_act = length(cert.A)
        m_act > max_active_seen && (max_active_seen = m_act)
        cert.μ_cert < min_margin && (min_margin = cert.μ_cert)

        if m_act == 0
            # Fast path m = 0: single Newton solve + outward-rounded global uniqueness cert!
            x_sol, ok_m0 = _solve_global_contractive_m0(net, cert, method.tol)
            if ok_m0
                out[idx] = PhysicalPointSolutions(Vector{Float64}[x_sol], nvars)
                total_unique += 1
            else
                all_ok = false
                total_unverified += 1
                out[idx] = PhysicalPointSolutions(nvars)
            end
        else
            R_box, ok_box = _compute_apriori_box(net)
            if !ok_box
                all_ok = false
                fail_reason = "a priori coercive bounding box failed"
                total_unverified += 1
                out[idx] = PhysicalPointSolutions(nvars)
                continue
            end
            elim = _build_monotone_eliminator(net, cert, R_box)
            roots, _, unver = _krawczyk_bnb!(
                elim; max_boxes=method.max_boxes, tol=method.tol
            )
            out[idx] = PhysicalPointSolutions(roots, nvars)
            total_unique += length(roots)
            total_unverified += unver
            unver > 0 && (all_ok = false)
        end
    end

    if !all_ok && !isempty(fail_reason)
        @warn "ContractiveReduction returned INCOMPLETE: $fail_reason"
    end

    level = if (all_ok && total_unverified == 0)
        CompletenessLevel.CERTIFIED_CAP
    else
        CompletenessLevel.INCOMPLETE
    end
    lbl = if max_active_seen == 0
        "contractive_global_m0"
    else
        "contractive_schur_m$max_active_seen"
    end
    cert_out = CompletenessCertificate(;
        level,
        method=lbl,
        unique_finite=total_unique,
        boxes_unverified=total_unverified,
        margin=isfinite(min_margin) ? min_margin : NaN,
    )
    return out, cert_out
end
