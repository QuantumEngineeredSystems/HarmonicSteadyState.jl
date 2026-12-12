"""
Rigorous a posteriori certification of periodic orbits in Fourier space via the
radii-polynomial (Urabe / Newton-Kantorovich) theorem in the Banach algebra ``\\ell^1``.

Reference: A. Hungria, J.-P. Lessard, J. D. Mireles James, "Rigorous numerics for analytic
solutions of differential equations: the radii polynomial approach", Math. Comp. 85 (2016),
1427-1459; M. Urabe, "Galerkin's procedure for nonlinear periodic systems", Arch. Rational
Mech. Anal. 20 (1965), 120-152.
"""

const _ScalarFn = FunctionWrapper{Float64,Tuple{Vector{Float64}}}
const _VecFn! = FunctionWrapper{Nothing,Tuple{Vector{Float64},Vector{Float64}}}
const _MatFn! = FunctionWrapper{Nothing,Tuple{Matrix{Float64},Vector{Float64}}}

struct _MonomialBound
    degree::Int
    has_velocity::Bool
    coeff_fn::_ScalarFn
end

struct _AnsatzComponent
    freq_fn::_ScalarFn
    cos_fn::_ScalarFn
    sin_fn::_ScalarFn
end

struct _ODEVerifier
    n::Int
    has_velocity_nonlinearity::Bool
    max_degree::Int
    M_fn!::_MatFn!
    N_fn!::_VecFn!
    dN_dx_fn!::_MatFn!
    dN_ddx_fn!::_MatFn!
    monomials::Vector{Vector{_MonomialBound}} # per equation i in 1:n
    ansatz::Vector{Vector{_AnsatzComponent}}  # per natural variable j in 1:n
end

# Precompute complex DFT matrix E[k+1, m+1] = (1/N) * exp(-2πi k m / N) for k in 0:Kmax.
function _dft_matrix(Kmax::Int, N::Int)
    E = Matrix{ComplexF64}(undef, Kmax + 1, N)
    invN = 1.0 / N
    for m in 0:(N - 1)
        E[1, m + 1] = invN
        if Kmax >= 1
            step = cis(-2π * m * invN)
            cur = step * invN
            for k in 1:Kmax
                E[k + 1, m + 1] = cur
                cur *= step
            end
        end
    end
    return E
end

# Exact complex Fourier coefficients of a real periodic signal on N equispaced points
# for k in -Kmax:Kmax, assuming N > 2 * Kmax.
function _dft_modes(vals::Vector{Float64}, E_dft::Matrix{ComplexF64})
    c = E_dft * vals
    Kmax = length(c) - 1
    out = Dict{Int,ComplexF64}()
    if abs(c[1]) > 1e-15
        out[0] = complex(real(c[1]))
    end
    for k in 1:Kmax
        val = c[k + 1]
        if abs(val) > 1e-15
            out[k] = val
            out[-k] = conj(val)
        end
    end
    return out
end

function _base_frequency(freqs::Vector{Float64}; tol=1e-9, max_den=1000)
    nz = filter(f -> abs(f) > tol, freqs)
    isempty(nz) &&
        throw(ArgumentError("Cannot certify a system with no nonzero harmonics."))
    ref = abs(first(nz))
    ratios = Rational{Int}[rationalize(Int, abs(f) / ref; tol) for f in nz]
    all(r -> denominator(r) <= max_den, ratios) || throw(
        ArgumentError("Radii-polynomial certification requires commensurate harmonics.")
    )
    return ref * float(reduce(gcd, ratios))
end

function _compile_scalar(expr::Num, vars::Vector{Num}; rules)
    sub = substitute_all(expr, rules)
    fn = Symbolics.build_function(sub, vars; expression=Val(false))
    f = fn isa Tuple ? fn[1] : fn
    return _ScalarFn(v -> Float64(real(f(v))))
end

function _compile_vector(exprs::Vector{Num}, vars::Vector{Num}; rules)
    sub = Num[substitute_all(e, rules) for e in exprs]
    _, f! = Symbolics.build_function(sub, vars; expression=Val(false), cse=true)
    return _VecFn!((out, v) -> (f!(out, v); nothing))
end

function _compile_real_matrix(mat::Matrix{Num}, vars::Vector{Num}; rules)
    J = substitute_all.(mat, Ref(rules))
    _, f! = Symbolics.build_function(J, vars; expression=Val(false), cse=true)
    return _MatFn!((out, v) -> (f!(out, v); nothing))
end

function _extract_monomial_bounds(
    expr::Num, X::Vector{Num}, DX::Vector{Num}, t_sym::Num, swept_syms::Vector{Num}, rules
)
    # Expand in X and DX, then inspect each additive term
    expanded = Symbolics.expand(substitute_all(expr, rules))
    state_set = Set(unwrap.(vcat(X, DX)))
    dx_set = Set(unwrap.(DX))
    tp_vars = Num[t_sym, swept_syms...]

    bounds = _MonomialBound[]
    for term in QuestBase.expanded_terms(unwrap(expanded))
        deg = 0
        has_dx = false
        coeff = Num(1)
        for factor in term.factors
            if factor in state_set
                deg += 1
                factor in dx_set && (has_dx = true)
            elseif SymbolicUtils.iscall(factor) && SymbolicUtils.operation(factor) === (^)
                base, expo = SymbolicUtils.arguments(factor)
                if base in state_set
                    c_exp = SymbolicUtils.unwrap_const(expo)
                    (c_exp isa Integer || (c_exp isa Real && isinteger(c_exp))) || throw(
                        ArgumentError(
                            "certify_solutions! requires integer polynomial powers in state variables.",
                        ),
                    )
                    p = Int(c_exp)
                    p >= 1 || throw(
                        ArgumentError(
                            "certify_solutions! requires positive polynomial powers in state variables.",
                        ),
                    )
                    deg += p
                    base in dx_set && (has_dx = true)
                else
                    coeff *= Num(factor)
                end
            else
                coeff *= Num(factor)
            end
        end
        if deg >= 2
            any(v -> unwrap(v) in state_set, Symbolics.get_variables(coeff)) && throw(
                ArgumentError(
                    "certify_solutions! requires polynomial nonlinearities in the state variables.",
                ),
            )
            fn = _compile_scalar(coeff, tp_vars; rules=Dict())
            push!(bounds, _MonomialBound(deg, has_dx, fn))
        elseif any(v -> unwrap(v) in state_set, Symbolics.get_variables(coeff))
            throw(
                ArgumentError(
                    "certify_solutions! requires polynomial nonlinearities in the state variables.",
                ),
            )
        end
    end
    return bounds
end

function _build_ode_verifier(res::Result)
    eom = source(res)
    eom isa HarmonicEquation{DifferentialEquation} || throw(
        ArgumentError(
            "certify_solutions! requires a Result derived from a DifferentialEquation."
        ),
    )
    any(hv -> hv.kind == LimitCycleFrequency, eom.variables) && throw(
        ArgumentError(
            "certify_solutions! currently supports forced/parametric periodic systems, not autonomous limit cycles.",
        ),
    )
    diff_eq = source(eom)
    isempty(diff_eq.complex_variables) || throw(
        ArgumentError("certify_solutions! currently supports real natural variables only."),
    )

    t_sym = only(get_independent_variables(diff_eq))
    nvars = collect(keys(diff_eq.equations))
    n = length(nvars)

    X = Num[declare_variable("__cert_x$i") for i in 1:n]
    DX = Num[declare_variable("__cert_dx$i") for i in 1:n]
    DDX = Num[declare_variable("__cert_ddx$i") for i in 1:n]

    # Substitute highest derivatives first so d(x,t,2) is replaced before d(x,t,1) and x
    subs_state = merge(
        Dict(d(nvars, t_sym, 2) .=> DDX), Dict(d(nvars, t_sym, 1) .=> DX), Dict(nvars .=> X)
    )

    rules = res.fixed_parameters
    swept_syms = collect(keys(res.swept_parameters))
    free_syms = _free_symbols(res)

    E_syms = Num[
        substitute_all(
            Symbolics.expand_derivatives(
                diff_eq.equations[v].lhs - diff_eq.equations[v].rhs
            ),
            subs_state,
        ) for v in nvars
    ]

    # Constant mass matrix M = ∂E/∂DDX
    M_mat = Matrix{Num}(undef, n, n)
    for i in 1:n, j in 1:n
        M_mat[i, j] = Symbolics.expand_derivatives(d(E_syms[i], DDX[j]))
    end
    state_set = Set(unwrap.(vcat(X, DX, DDX)))
    if any(
        e -> any(
            v -> unwrap(v) in state_set,
            Symbolics.get_variables(substitute_all(e, rules)),
        ),
        M_mat,
    )
        throw(ArgumentError("certify_solutions! requires a state-independent mass matrix."))
    end
    M_fn = _compile_real_matrix(M_mat, swept_syms; rules)

    # Remaining part N = E - M * DDX (evaluated at DDX = 0)
    zero_ddx = Dict(DDX .=> 0)
    N_syms = Num[substitute_all(e, zero_ddx) for e in E_syms]

    # Compile N, ∂N/∂X, ∂N/∂DX as functions of [X..., DX..., t, swept...]
    eval_vars = Num[X..., DX..., t_sym, swept_syms...]
    N_fn = _compile_vector(N_syms, eval_vars; rules)

    dN_dx_mat = Matrix{Num}(undef, n, n)
    dN_ddx_mat = Matrix{Num}(undef, n, n)
    for i in 1:n, j in 1:n
        dN_dx_mat[i, j] = Symbolics.expand_derivatives(d(N_syms[i], X[j]))
        dN_ddx_mat[i, j] = Symbolics.expand_derivatives(d(N_syms[i], DX[j]))
    end
    dN_dx_fn = _compile_real_matrix(dN_dx_mat, eval_vars; rules)
    dN_ddx_fn = _compile_real_matrix(dN_ddx_mat, eval_vars; rules)

    monomials = [
        _extract_monomial_bounds(N_syms[i], X, DX, t_sym, swept_syms, rules) for i in 1:n
    ]
    has_vel_nl = any(any(m -> m.has_velocity, ms) for ms in monomials)
    max_deg = maximum((maximum((m.degree for m in ms); init=1) for ms in monomials); init=1)

    # Compile ansatz evaluators per natural variable
    ansatz_subs = Dict(get_variables(eom) .=> remove_brackets.(get_variables(eom)))
    ansatz_compiled = map(nvars) do xvar
        comps = eom.ansatz[xvar]
        return [
            _AnsatzComponent(
                _compile_scalar(c.frequency, swept_syms; rules),
                _compile_scalar(substitute_all(c.cosine, ansatz_subs), free_syms; rules),
                _compile_scalar(substitute_all(c.sine, ansatz_subs), free_syms; rules),
            ) for c in comps
        ]
    end

    return _ODEVerifier(
        n, has_vel_nl, max_deg, M_fn, N_fn, dN_dx_fn, dN_ddx_fn, monomials, ansatz_compiled
    )
end

# Matrix 1-norm: max_j sum_i |A_{ij}|
_mat_l1_norm(A::AbstractMatrix) = maximum(sum(abs, view(A, :, j)) for j in axes(A, 2))

# Rigorous upper bound on sup_{|k| > M_cert} ||L(k)^{-1}||_1 (and optionally |k|ω ||L(k)^{-1}||_1)
function _tail_inverse_bound(
    M::Matrix{Float64},
    C::Matrix{Float64},
    K::Matrix{Float64},
    ω::Float64,
    M_cert::Int;
    weight_vel::Bool=false,
)
    L(k) = (-(k * ω)^2) .* M .+ (im * k * ω) .* C .+ K
    # Determine whether system is 2nd-order (M invertible) or 1st-order (M == 0, C invertible)
    if all(iszero, M)
        minimum(svdvals(C)) < 1e-13 && return Inf
        Cinv = inv(C)
        Cinv_norm = _mat_l1_norm(Cinv)
        μ0 = _mat_l1_norm(Cinv * K)
        # Neumann condition: μ0 / (|k| ω) <= 1/2 => |k| >= ceil(2 μ0 / ω)
        K_asym = max(M_cert + 1, ceil(Int, 2 * μ0 / ω) + 1)
        bound = 0.0
        for k in (M_cert + 1):K_asym
            Lk = L(k)
            minimum(svdvals(Lk)) < 1e-13 && return Inf
            w = weight_vel ? max(1.0, k * ω) : 1.0
            bound = max(bound, w * _mat_l1_norm(inv(Lk)))
        end
        # For |k| > K_asym: ||L(k)^{-1}||_1 <= 2 ||C^{-1}||_1 / (|k| ω)
        asym = weight_vel ? 2 * Cinv_norm : 2 * Cinv_norm / ((K_asym + 1) * ω)
        return max(bound, asym)
    else
        minimum(svdvals(M)) < 1e-13 && return Inf
        Minv = inv(M)
        Minv_norm = _mat_l1_norm(Minv)
        μ1 = _mat_l1_norm(Minv * C)
        μ0 = _mat_l1_norm(Minv * K)
        # Need μ1/(kω) + μ0/(kω)^2 <= 1/2
        k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2 * μ0)) / ω) + 1
        K_asym = max(M_cert + 1, k_req)
        bound = 0.0
        for k in (M_cert + 1):K_asym
            Lk = L(k)
            minimum(svdvals(Lk)) < 1e-13 && return Inf
            w = weight_vel ? max(1.0, k * ω) : 1.0
            bound = max(bound, w * _mat_l1_norm(inv(Lk)))
        end
        # For |k| > K_asym: ||L(k)^{-1}||_1 <= 2 ||M^{-1}||_1 / (k^2 ω^2)
        k_next = K_asym + 1
        w_asym = weight_vel ? max(1.0, k_next * ω) : 1.0
        asym = w_asym * 2 * Minv_norm / ((k_next * ω)^2)
        return max(bound, asym)
    end
end

function _solve_radii_polynomial(
    Y0::Float64,
    Z1::Float64,
    A_norm::Float64,
    a_norm::Float64,
    deg_coeffs::Vector{Pair{Int,Float64}},
)
    (isfinite(Y0) && isfinite(Z1) && isfinite(A_norm) && Z1 < 1.0) || return (false, Inf)
    if isempty(deg_coeffs)
        # Linear problem: p(r) = (Z1 - 1) r + Y0 < 0 for r > Y0 / (1 - Z1)
        return (true, Y0 / (1.0 - Z1))
    end
    # p(r) = A_norm * r * sum_{(p, Cp)} p * Cp * ((a_norm + r)^(p-1) - a_norm^(p-1)) + (Z1 - 1) r + Y0
    function eval_p(r::Float64)
        Δ = 0.0
        for (p, Cp) in deg_coeffs
            Δ += p * Cp * ((a_norm + r)^(p - 1) - a_norm^(p - 1))
        end
        return A_norm * r * Δ + (Z1 - 1.0) * r + Y0
    end
    function eval_dp(r::Float64)
        # d/dr [ r * ((a+r)^(p-1) - a^(p-1)) ] = ((a+r)^(p-1) - a^(p-1)) + r*(p-1)*(a+r)^(p-2)
        dΔ = 0.0
        for (p, Cp) in deg_coeffs
            dΔ +=
                p *
                Cp *
                (
                    ((a_norm + r)^(p - 1) - a_norm^(p - 1)) +
                    r * (p - 1) * (a_norm + r)^(p - 2)
                )
        end
        return A_norm * dΔ + (Z1 - 1.0)
    end

    # Find unique positive minimum r_star where p'(r_star) = 0
    r_hi = max(1e-6, 2.0 * Y0 / (1.0 - Z1))
    for _ in 1:60
        eval_dp(r_hi) > 0.0 && break
        r_hi *= 2.0
    end
    eval_dp(r_hi) <= 0.0 && return (false, Inf)
    r_lo = 0.0
    for _ in 1:60
        r_mid = 0.5 * (r_lo + r_hi)
        if eval_dp(r_mid) < 0.0
            r_lo = r_mid
        else
            r_hi = r_mid
        end
    end
    r_star = 0.5 * (r_lo + r_hi)
    p_min = eval_p(r_star)
    p_min < 0.0 || return (false, Inf)

    # Smallest positive root r_min in (0, r_star); return upper bracket so p(r_min) < 0
    a_lo, a_hi = 0.0, r_star
    for _ in 1:60
        mid = 0.5 * (a_lo + a_hi)
        if eval_p(mid) < 0.0
            a_hi = mid
        else
            a_lo = mid
        end
    end
    return (true, a_hi)
end

function _assemble_fourier_system(
    v::_ODEVerifier,
    a_cur::Vector{Dict{Int,ComplexF64}},
    M_mat::Matrix{Float64},
    C_avg::Matrix{Float64},
    K_avg::Matrix{Float64},
    swept_vals::Vector{Float64},
    ω::Float64,
    M_cert::Int,
    Kmax::Int,
    N_fft::Int,
    E_dft::Matrix{ComplexF64},
)
    n = v.n
    T = 2π / ω
    res_grid = [Vector{Float64}(undef, N_fft) for _ in 1:n]
    J_x_grid = [Vector{Float64}(undef, N_fft) for _ in 1:n, _ in 1:n]
    J_dx_grid = [Vector{Float64}(undef, N_fft) for _ in 1:n, _ in 1:n]

    tp_buf = Vector{Float64}(undef, 2n + 1 + length(swept_vals))
    tp_buf[(2n + 2):end] .= swept_vals
    x_t = zeros(Float64, n)
    dx_t = zeros(Float64, n)
    ddx_t = zeros(Float64, n)
    N_val = Vector{Float64}(undef, n)
    dNx = Matrix{Float64}(undef, n, n)
    dNdx = Matrix{Float64}(undef, n, n)

    # Extract active non-negative modes (using conjugate symmetry a[-k] = conj(a[k]))
    active_modes = [Tuple{Int,ComplexF64}[] for _ in 1:n]
    for j in 1:n
        for (k, ak) in a_cur[j]
            k >= 0 && push!(active_modes[j], (k, ak))
        end
    end

    for m in 0:(N_fft - 1)
        tm = m * T / N_fft
        for j in 1:n
            xv = 0.0
            dxv = 0.0
            ddxv = 0.0
            for (k, ak) in active_modes[j]
                if k == 0
                    xv += real(ak)
                else
                    # E_dft[k+1, m+1] = exp(-i k ω tm) / N_fft
                    e = conj(E_dft[k + 1, m + 1]) * N_fft
                    term = ak * e
                    kw = k * ω
                    xv += 2.0 * real(term)
                    dxv += 2.0 * real((im * kw) * term)
                    ddxv += 2.0 * real((-(kw^2)) * term)
                end
            end
            x_t[j] = xv
            dx_t[j] = dxv
            ddx_t[j] = ddxv
        end
        tp_buf[1:n] .= x_t
        tp_buf[(n + 1):(2n)] .= dx_t
        tp_buf[2n + 1] = tm

        v.N_fn!(N_val, tp_buf)
        @inbounds for i in 1:n
            acc = N_val[i]
            for j in 1:n
                acc += M_mat[i, j] * ddx_t[j]
            end
            res_grid[i][m + 1] = acc
        end

        v.dN_dx_fn!(dNx, tp_buf)
        v.dN_ddx_fn!(dNdx, tp_buf)
        @inbounds for i in 1:n, j in 1:n
            J_x_grid[i, j][m + 1] = dNx[i, j] - K_avg[i, j]
            J_dx_grid[i, j][m + 1] = dNdx[i, j] - C_avg[i, j]
        end
    end

    F_hat = [_dft_modes(res_grid[i], E_dft) for i in 1:n]
    Q_x = [_dft_modes(J_x_grid[i, j], E_dft) for i in 1:n, j in 1:n]
    Q_dx = [_dft_modes(J_dx_grid[i, j], E_dft) for i in 1:n, j in 1:n]

    modes = (-M_cert):M_cert
    N_fin = n * length(modes)
    mode_idx(i, k) = (k + M_cert) * n + i
    L_op(k) = (-(k * ω)^2) .* M_mat .+ (im * k * ω) .* C_avg .+ K_avg

    F_M_vec = zeros(ComplexF64, N_fin)
    DF_M = zeros(ComplexF64, N_fin, N_fin)
    for k in modes
        Lk = L_op(k)
        for i in 1:n
            F_M_vec[mode_idx(i, k)] = get(F_hat[i], k, 0.0im)
            for j in 1:n
                DF_M[mode_idx(i, k), mode_idx(j, k)] += Lk[i, j]
            end
        end
        for l in modes
            dk = k - l
            for i in 1:n, j in 1:n
                c_x = get(Q_x[i, j], dk, 0.0im)
                c_dx = get(Q_dx[i, j], dk, 0.0im)
                if !iszero(c_x) || !iszero(c_dx)
                    DF_M[mode_idx(i, k), mode_idx(j, l)] += c_x + (im * l * ω) * c_dx
                end
            end
        end
    end

    return F_hat, Q_x, Q_dx, F_M_vec, DF_M
end

function _fourier_newton_refine(
    v::_ODEVerifier,
    a_bar::Vector{Dict{Int,ComplexF64}},
    kept_modes::Vector{Set{Int}},
    M_mat::Matrix{Float64},
    C_avg::Matrix{Float64},
    K_avg::Matrix{Float64},
    swept_vals::Vector{Float64},
    ω::Float64,
    M_cert::Int,
    Kmax::Int,
    N_fft::Int,
    E_dft::Matrix{ComplexF64};
    maxiter::Int=15,
)
    n = v.n
    modes = (-M_cert):M_cert
    N_fin = n * length(modes)
    mode_idx(i, k) = (k + M_cert) * n + i

    a_cur = [copy(a_bar[j]) for j in 1:n]
    F_hat, Q_x, Q_dx, F_M_vec, DF_M = _assemble_fourier_system(
        v, a_cur, M_mat, C_avg, K_avg, swept_vals, ω, M_cert, Kmax, N_fft, E_dft
    )

    # Stage 1a: Lyapunov-Schmidt tail warm-start (2 frozen-kept steps).
    # Populates omitted harmonics a_tail(a_kept) without shifting a_kept, preventing
    # Newton from jumping across nearby folds on low-harmonic HB branches.
    tail_idx = Int[mode_idx(j, k) for k in modes for j in 1:n if !(k in kept_modes[j])]
    if !isempty(tail_idx)
        for _ in 1:2
            F_tail = F_M_vec[tail_idx]
            sqrt(sum(abs2, F_tail)) < 1e-10 && break
            DF_tail_lu = LinearAlgebra.lu(DF_M[tail_idx, tail_idx]; check=false)
            LinearAlgebra.issuccess(DF_tail_lu) || break
            da_tail = DF_tail_lu \ F_tail
            all(isfinite, da_tail) || break
            da_norm = sqrt(sum(abs2, da_tail))
            step = da_norm > 1.0 ? 1.0 / da_norm : 1.0
            da_full = zeros(ComplexF64, N_fin)
            da_full[tail_idx] .= da_tail
            a_next = [Dict{Int,ComplexF64}() for _ in 1:n]
            for j in 1:n, k in 0:M_cert
                if k == 0
                    val = real(get(a_cur[j], 0, 0.0im) - step * da_full[mode_idx(j, 0)])
                    abs(val) > 1e-15 && (a_next[j][0] = complex(val))
                else
                    vp = get(a_cur[j], k, 0.0im) - step * da_full[mode_idx(j, k)]
                    vm = get(a_cur[j], -k, 0.0im) - step * da_full[mode_idx(j, -k)]
                    avg = 0.5 * (vp + conj(vm))
                    if abs(avg) > 1e-15
                        a_next[j][k] = avg
                        a_next[j][-k] = conj(avg)
                    end
                end
            end
            F_hat2, Q_x2, Q_dx2, F_M_vec2, DF_M2 = _assemble_fourier_system(
                v, a_next, M_mat, C_avg, K_avg, swept_vals, ω, M_cert, Kmax, N_fft, E_dft
            )
            if sqrt(sum(abs2, F_M_vec2[tail_idx])) < sqrt(sum(abs2, F_tail))
                a_cur, F_hat, Q_x, Q_dx, F_M_vec, DF_M = a_next,
                F_hat2, Q_x2, Q_dx2, F_M_vec2,
                DF_M2
            else
                break
            end
        end
    end

    for _ in 1:maxiter
        res_norm = sqrt(sum(abs2, F_M_vec))
        res_norm < 1e-10 && break
        F_lu = LinearAlgebra.lu(DF_M; check=false)
        LinearAlgebra.issuccess(F_lu) ||
            return (false, a_cur, F_hat, Q_x, Q_dx, F_M_vec, DF_M)
        da = F_lu \ F_M_vec
        all(isfinite, da) || return (false, a_cur, F_hat, Q_x, Q_dx, F_M_vec, DF_M)
        da_norm = sqrt(sum(abs2, da))
        step = da_norm > 1.0 ? 1.0 / da_norm : 1.0

        # Apply damped step with conjugate symmetry a[-k] = conj(a[k])
        a_next = [Dict{Int,ComplexF64}() for _ in 1:n]
        for j in 1:n, k in 0:M_cert
            if k == 0
                val = real(get(a_cur[j], 0, 0.0im) - step * da[mode_idx(j, 0)])
                abs(val) > 1e-15 && (a_next[j][0] = complex(val))
            else
                vp = get(a_cur[j], k, 0.0im) - step * da[mode_idx(j, k)]
                vm = get(a_cur[j], -k, 0.0im) - step * da[mode_idx(j, -k)]
                avg = 0.5 * (vp + conj(vm))
                if abs(avg) > 1e-15
                    a_next[j][k] = avg
                    a_next[j][-k] = conj(avg)
                end
            end
        end

        F_hat2, Q_x2, Q_dx2, F_M_vec2, DF_M2 = _assemble_fourier_system(
            v, a_next, M_mat, C_avg, K_avg, swept_vals, ω, M_cert, Kmax, N_fft, E_dft
        )
        if sqrt(sum(abs2, F_M_vec2)) > 5.0 * res_norm + 1e-8
            # One backtracking halving
            step *= 0.5
            a_next = [Dict{Int,ComplexF64}() for _ in 1:n]
            for j in 1:n, k in 0:M_cert
                if k == 0
                    val = real(get(a_cur[j], 0, 0.0im) - step * da[mode_idx(j, 0)])
                    abs(val) > 1e-15 && (a_next[j][0] = complex(val))
                else
                    vp = get(a_cur[j], k, 0.0im) - step * da[mode_idx(j, k)]
                    vm = get(a_cur[j], -k, 0.0im) - step * da[mode_idx(j, -k)]
                    avg = 0.5 * (vp + conj(vm))
                    if abs(avg) > 1e-15
                        a_next[j][k] = avg
                        a_next[j][-k] = conj(avg)
                    end
                end
            end
            F_hat2, Q_x2, Q_dx2, F_M_vec2, DF_M2 = _assemble_fourier_system(
                v, a_next, M_mat, C_avg, K_avg, swept_vals, ω, M_cert, Kmax, N_fft, E_dft
            )
        end
        a_cur, F_hat, Q_x, Q_dx, F_M_vec, DF_M = a_next,
        F_hat2, Q_x2, Q_dx2, F_M_vec2,
        DF_M2
        any(d -> sum(abs, values(d); init=0.0) > 1e3, a_cur) &&
            return (false, a_cur, F_hat, Q_x, Q_dx, F_M_vec, DF_M)
    end

    converged = sqrt(sum(abs2, F_M_vec)) < 1e-8
    return (converged, a_cur, F_hat, Q_x, Q_dx, F_M_vec, DF_M)
end

function _certify_single_root(
    v::_ODEVerifier,
    free_vals::Vector{Float64},
    swept_vals::Vector{Float64},
    max_harmonic::Union{Nothing,Int};
    refine::Bool=true,
    max_shift::Float64=0.5,
    dft_cache::Union{Nothing,Dict{Tuple{Int,Int},Matrix{ComplexF64}}}=nothing,
)
    n = v.n
    # 1. Reconstruct Fourier candidate a_bar from ansatz
    freqs = Float64[]
    raw_comps = Vector{Vector{Tuple{Float64,Float64,Float64}}}(undef, n)
    for j in 1:n
        raw_comps[j] = Tuple{Float64,Float64,Float64}[]
        for ac in v.ansatz[j]
            f = ac.freq_fn(swept_vals)
            c = ac.cos_fn(free_vals)
            s = ac.sin_fn(free_vals)
            push!(freqs, f)
            push!(raw_comps[j], (f, c, s))
        end
    end
    ω = _base_frequency(freqs)

    a_bar = [Dict{Int,ComplexF64}() for _ in 1:n]
    kept_modes = [Set{Int}() for _ in 1:n]
    M0 = 0
    for j in 1:n, (f, c, s) in raw_comps[j]
        k = round(Int, f / ω)
        M0 = max(M0, abs(k))
        push!(kept_modes[j], k, -k)
        if k == 0
            a_bar[j][0] = get(a_bar[j], 0, 0.0im) + c
        else
            a_bar[j][k] = get(a_bar[j], k, 0.0im) + (c - im * s) / 2
            a_bar[j][-k] = get(a_bar[j], -k, 0.0im) + (c + im * s) / 2
        end
    end

    M_cert = if isnothing(max_harmonic)
        min(25, max(3 * M0, ceil(Int, 8.0 / ω), 11))
    else
        max(max_harmonic, M0)
    end
    # Alias-free DFT size: covers residual up to d*M_cert (when refining) or d*M0
    M_active = refine ? M_cert : M0
    Kmax = max(v.max_degree * M_active + 4, M_cert + 4)
    N_fft = max(64, 2 * Kmax + 2)
    T = 2π / ω
    E_dft = if isnothing(dft_cache)
        _dft_matrix(Kmax, N_fft)
    else
        get!(() -> _dft_matrix(Kmax, N_fft), dft_cache, (Kmax, N_fft))
    end

    # 2. Evaluate constant mass matrix M and time-averaged linear matrices C, K at zero state
    M_mat = Matrix{Float64}(undef, n, n)
    v.M_fn!(M_mat, swept_vals)
    C_avg = zeros(Float64, n, n)
    K_avg = zeros(Float64, n, n)
    dNx_buf = Matrix{Float64}(undef, n, n)
    dNdx_buf = Matrix{Float64}(undef, n, n)
    tp_buf = Vector{Float64}(undef, 2n + 1 + length(swept_vals))
    tp_buf[1:(2n)] .= 0.0
    tp_buf[(2n + 2):end] .= swept_vals
    for m in 0:(N_fft - 1)
        tp_buf[2n + 1] = m * T / N_fft
        v.dN_dx_fn!(dNx_buf, tp_buf)
        v.dN_ddx_fn!(dNdx_buf, tp_buf)
        K_avg .+= dNx_buf
        C_avg .+= dNdx_buf
    end
    K_avg ./= N_fft
    C_avg ./= N_fft

    # 3. Assemble (and optionally refine via algebraic Fourier-Newton)
    a_cert = a_bar
    if refine
        conv, a_ref, F_hat, Q_x, Q_dx, F_M_vec, DF_M = _fourier_newton_refine(
            v,
            a_bar,
            kept_modes,
            M_mat,
            C_avg,
            K_avg,
            swept_vals,
            ω,
            M_cert,
            Kmax,
            N_fft,
            E_dft,
        )
        conv || return (false, Inf, a_ref, Inf)
        # Check branch persistence on the retained harmonics
        kept_diff_sq = 0.0
        kept_base_sq = 0.0
        for j in 1:n, k in kept_modes[j]
            v0 = get(a_bar[j], k, 0.0im)
            v1 = get(a_ref[j], k, 0.0im)
            kept_diff_sq += abs2(v1 - v0)
            kept_base_sq += abs2(v0)
        end
        shift_kept = sqrt(kept_diff_sq) / max(sqrt(kept_base_sq), 1e-12)
        shift_kept < max_shift || return (false, Inf, a_ref, Inf)
        a_cert = a_ref
    else
        F_hat, Q_x, Q_dx, F_M_vec, DF_M = _assemble_fourier_system(
            v, a_bar, M_mat, C_avg, K_avg, swept_vals, ω, M_cert, Kmax, N_fft, E_dft
        )
    end

    modes = (-M_cert):M_cert
    N_fin = n * length(modes)
    mode_idx(i, k) = (k + M_cert) * n + i
    L_op(k) = (-(k * ω)^2) .* M_mat .+ (im * k * ω) .* C_avg .+ K_avg

    minimum(svdvals(DF_M)) < 1e-13 && return (false, Inf, a_cert, Inf)
    A_M = inv(DF_M)

    # Weight function for Banach space norm: w(k) = 1 (or max(1, |k|ω) if velocity nonlinearities)
    w_k(k) = v.has_velocity_nonlinearity ? max(1.0, abs(k) * ω) : 1.0

    # 6. Y0 = ||A F(a_cert)||
    AF_fin = A_M * F_M_vec
    Y0_fin = 0.0
    for k in modes, i in 1:n
        Y0_fin += w_k(k) * abs(AF_fin[mode_idx(i, k)])
    end
    Y0_tail = 0.0
    for k in (-Kmax):Kmax
        abs(k) <= M_cert && continue
        fk = ComplexF64[get(F_hat[i], k, 0.0im) for i in 1:n]
        all(iszero, fk) && continue
        Lk = L_op(k)
        minimum(svdvals(Lk)) < 1e-13 && return (false, Inf, a_cert, Inf)
        Y0_tail += w_k(k) * sum(abs, Lk \ fk)
    end
    Y0 = Y0_fin + Y0_tail

    # 7. Tail inverse bound sup_{|k| > M_cert} w(k) ||L(k)^{-1}||_1
    tail_L_inv = _tail_inverse_bound(
        M_mat, C_avg, K_avg, ω, M_cert; weight_vel=v.has_velocity_nonlinearity
    )
    isfinite(tail_L_inv) || return (false, Inf, a_cert, Inf)

    # 8. Z1 bound = max(Z1_f2t, Z1_t2f + Z1_t2t)
    Z1_f2t = 0.0
    for l in modes, j in 1:n
        col_norm = 0.0
        wl = w_k(l)
        for k in (-Kmax):Kmax
            abs(k) <= M_cert && continue
            dk = k - l
            vec_k = ComplexF64[
                get(Q_x[i, j], dk, 0.0im) + (im * l * ω) * get(Q_dx[i, j], dk, 0.0im) for
                i in 1:n
            ]
            all(iszero, vec_k) && continue
            col_norm += w_k(k) * sum(abs, L_op(k) \ vec_k) / wl
        end
        col_norm > Z1_f2t && (Z1_f2t = col_norm)
    end

    Z1_t2f = 0.0
    L_lim = M_cert + Kmax
    for l in (-L_lim):L_lim
        abs(l) <= M_cert && continue
        wl = w_k(l)
        for j in 1:n
            col_vec = zeros(ComplexF64, N_fin)
            has_nz = false
            for k in modes
                dk = k - l
                for i in 1:n
                    c =
                        get(Q_x[i, j], dk, 0.0im) +
                        (im * l * ω) * get(Q_dx[i, j], dk, 0.0im)
                    if !iszero(c)
                        col_vec[mode_idx(i, k)] = c
                        has_nz = true
                    end
                end
            end
            has_nz || continue
            mapped = A_M * col_vec
            s = 0.0
            for k in modes, i in 1:n
                s += w_k(k) * abs(mapped[mode_idx(i, k)]) / wl
            end
            s > Z1_t2f && (Z1_t2f = s)
        end
    end

    Q_norm = 0.0
    for j in 1:n
        s = 0.0
        for i in 1:n
            s += sum(abs, values(Q_x[i, j]); init=0.0)
            if v.has_velocity_nonlinearity
                s += sum(abs, values(Q_dx[i, j]); init=0.0)
            elseif !isempty(Q_dx[i, j])
                return (false, Inf, a_cert, Inf)
            end
        end
        s > Q_norm && (Q_norm = s)
    end
    Z1_t2t = tail_L_inv * Q_norm
    Z1 = max(Z1_f2t, Z1_t2f + Z1_t2t)

    # 9. ||A|| in weighted l^1 -> unweighted l^1
    A_M_norm = 0.0
    for col in 1:N_fin
        s = 0.0
        for k in modes, i in 1:n
            s += w_k(k) * abs(A_M[mode_idx(i, k), col])
        end
        s > A_M_norm && (A_M_norm = s)
    end
    A_norm = max(A_M_norm, tail_L_inv)

    # 10. ||a_cert||_X and degree-p monomial coefficient bounds
    a_norm = sum(
        sum(w_k(k) * abs(ak) for (k, ak) in a_cert[j]; init=0.0) for j in 1:n; init=0.0
    )
    deg_map = Dict{Int,Float64}()
    tp_c = Vector{Float64}(undef, 1 + length(swept_vals))
    tp_c[2:end] .= swept_vals
    c_grid = Vector{Float64}(undef, N_fft)
    for i in 1:n, mb in v.monomials[i]
        for m in 0:(N_fft - 1)
            tp_c[1] = m * T / N_fft
            c_grid[m + 1] = mb.coeff_fn(tp_c)
        end
        c_l1 = sum(abs, values(_dft_modes(c_grid, E_dft)); init=0.0)
        deg_map[mb.degree] = get(deg_map, mb.degree, 0.0) + c_l1
    end
    deg_coeffs = sort!(collect(deg_map); by=first)

    ok, r_ref = _solve_radii_polynomial(Y0, Z1, A_norm, a_norm, deg_coeffs)
    ok || return (false, Inf, a_cert, Inf)

    # Distance from original HB root a_bar to refined orbit a_cert in l^1 (bounds L_inf!)
    refine_dist = 0.0
    for j in 1:n
        all_k = union(keys(a_bar[j]), keys(a_cert[j]))
        for k in all_k
            refine_dist += abs(get(a_cert[j], k, 0.0im) - get(a_bar[j], k, 0.0im))
        end
    end
    return (true, refine_dist + r_ref, a_cert, refine_dist)
end

function _orbit_distance(a1::Vector{Dict{Int,ComplexF64}}, a2::Vector{Dict{Int,ComplexF64}})
    d = 0.0
    for j in eachindex(a1)
        for k in union(keys(a1[j]), keys(a2[j]))
            d += abs(get(a1[j], k, 0.0im) - get(a2[j], k, 0.0im))
        end
    end
    return d
end

"""
$(TYPEDSIGNATURES)

Certify which physical steady states in `res` correspond to genuine periodic orbits of the
underlying `DifferentialEquation` using algebraic Fourier-Newton refinement followed by the
Fourier-space ``\\ell^1`` radii-polynomial (Urabe / Newton-Kantorovich) theorem.

Stores the resulting boolean classification under `res.classes["verified"]` and returns an
array of rigorous ``L^\\infty`` error bounds (in the same shape as `res.solutions`): if a
solution is certified with radius `r`, there exists a unique exact periodic orbit
``x^*(t)`` of the original ODE satisfying ``\\|x^* - \\bar{x}\\|_\\infty \\le r``.
Uncertified physical solutions receive `Inf`, and non-physical solutions receive `NaN`.

Keywords:
- `refine=true`: refine each candidate via damped Fourier-Newton on the exact ODE before
  certifying (and deduplicate multiple HB roots that converge to the same exact orbit),
  allowing low-harmonic HB branches to be certified while still rejecting spurious roots.
- `max_harmonic=nothing`: finite Fourier cutoff used for refinement and Hill-matrix
  inversion (defaults to `min(25, max(3 * M_0, ceil(Int, 8 / ω), 11))`).
"""
function _try_build_ode_verifier(res::Result)
    (isempty(res.solutions) || branch_count(res) == 0) && return nothing
    eom = source(res)
    eom isa HarmonicEquation{DifferentialEquation} || return nothing
    # Krylov-Bogoliubov averaged equations use Lie-transformed coordinates, not raw Fourier modes
    (hasproperty(eom, :last_order) && !isempty(eom.last_order)) && return nothing
    any(hv -> hv.kind == LimitCycleFrequency, eom.variables) && return nothing
    diff_eq = source(eom)
    isempty(diff_eq.complex_variables) || return nothing
    try
        return _build_ode_verifier(res)
    catch e
        e isa ArgumentError && return nothing
        rethrow()
    end
end

function _filter_hb_physical!(res::Result)
    verifier = _try_build_ode_verifier(res)
    isnothing(verifier) && return nothing

    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    phys_class = res.classes["physical"]
    n_branches = branch_count(res)

    batches = collect(
        Iterators.partition(
            CartesianIndices(res.solutions),
            max(1, ceil(Int, length(res.solutions) / Threads.nthreads())),
        ),
    )
    Threads.@threads for batch in batches
        dft_cache = Dict{Tuple{Int,Int},Matrix{ComplexF64}}()
        swept_vals = Vector{Float64}(undef, n_pars)
        free_vals = Vector{Float64}(undef, n_vars + n_pars)
        for idx in batch
            for i in 1:n_pars
                swept_vals[i] = Float64(real(pars[i][idx[i]]))
            end
            free_vals[(n_vars + 1):end] .= swept_vals

            certified_orbits = Tuple{Int,Vector{Dict{Int,ComplexF64}},Float64}[]
            point_verified = falses(n_branches)
            point_supported = true
            for b in 1:n_branches
                phys_class[idx][b] || continue
                free_vals[1:n_vars] .= real.(res.solutions[idx][b])
                local ok, a_cert, ref_dist
                try
                    ok, _, a_cert, ref_dist = _certify_single_root(
                        verifier, free_vals, swept_vals, nothing; refine=true, dft_cache
                    )
                catch e
                    if e isa ArgumentError
                        point_supported = false
                        break
                    end
                    rethrow()
                end
                if ok
                    dup = findfirst(
                        entry -> _orbit_distance(entry[2], a_cert) < 1e-4, certified_orbits
                    )
                    if isnothing(dup)
                        push!(certified_orbits, (b, a_cert, ref_dist))
                        point_verified[b] = true
                    elseif ref_dist < certified_orbits[dup][3]
                        old_b = certified_orbits[dup][1]
                        point_verified[old_b] = false
                        certified_orbits[dup] = (b, a_cert, ref_dist)
                        point_verified[b] = true
                    end
                end
            end
            if point_supported
                phys_class[idx] .&= point_verified
            end
        end
    end
    return nothing
end

function certify_solutions!(
    res::Result{D,S}; max_harmonic::Union{Nothing,Int}=nothing, refine::Bool=true
) where {D,S}
    verifier = _build_ode_verifier(res)
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    n_branches = branch_count(res)

    verified = _similar(BitVector, res)
    radii = [fill(NaN, n_branches) for _ in CartesianIndices(res.solutions)]

    batches = collect(
        Iterators.partition(
            CartesianIndices(res.solutions),
            max(1, ceil(Int, length(res.solutions) / Threads.nthreads())),
        ),
    )
    Threads.@threads for batch in batches
        dft_cache = Dict{Tuple{Int,Int},Matrix{ComplexF64}}()
        swept_vals = Vector{Float64}(undef, n_pars)
        free_vals = Vector{Float64}(undef, n_vars + n_pars)
        for idx in batch
            for i in 1:n_pars
                swept_vals[i] = Float64(real(pars[i][idx[i]]))
            end
            free_vals[(n_vars + 1):end] .= swept_vals

            # Track certified orbits at this parameter point to deduplicate
            certified_orbits = Tuple{Int,Vector{Dict{Int,ComplexF64}},Float64}[]
            for b in 1:n_branches
                sol = res.solutions[idx][b]
                if !_is_physical(sol)
                    verified[idx][b] = false
                    radii[idx][b] = NaN
                    continue
                end
                free_vals[1:n_vars] .= real.(sol)
                ok, r, a_cert, ref_dist = _certify_single_root(
                    verifier, free_vals, swept_vals, max_harmonic; refine, dft_cache
                )
                if ok
                    dup = findfirst(
                        entry -> _orbit_distance(entry[2], a_cert) < 1e-4, certified_orbits
                    )
                    if isnothing(dup)
                        push!(certified_orbits, (b, a_cert, ref_dist))
                        verified[idx][b] = true
                        radii[idx][b] = r
                    elseif ref_dist < certified_orbits[dup][3]
                        old_b = certified_orbits[dup][1]
                        verified[idx][old_b] = false
                        radii[idx][old_b] = Inf
                        certified_orbits[dup] = (b, a_cert, ref_dist)
                        verified[idx][b] = true
                        radii[idx][b] = r
                    else
                        verified[idx][b] = false
                        radii[idx][b] = Inf
                    end
                else
                    verified[idx][b] = false
                    radii[idx][b] = Inf
                end
            end
        end
    end

    res.classes["verified"] = verified
    return radii
end
