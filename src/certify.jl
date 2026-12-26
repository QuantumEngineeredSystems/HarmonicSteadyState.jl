"""
Rigorous a posteriori certification of periodic orbits in Fourier space via the
radii-polynomial (Urabe / Newton-Kantorovich) theorem in the Banach algebra ``\\ell^1``.

Reference: A. Hungria, J.-P. Lessard, J. D. Mireles James, "Rigorous numerics for analytic
solutions of differential equations: the radii polynomial approach", Math. Comp. 85 (2016),
1427-1459; M. Urabe, "Galerkin's procedure for nonlinear periodic systems", Arch. Rational
Mech. Anal. 20 (1965), 120-152.
"""

struct _ODEVerifier
    n::Int
    has_velocity_nonlinearity::Bool
    max_degree::Int
    n_swept::Int
    n_free::Int
    M_is_const::Bool
    M_const::Matrix{Float64}
    M_seq::SLP.InstructionSequence
    N_jac_seq::SLP.InstructionSequence
    monomial_seq::SLP.InstructionSequence
    monomial_deg::Vector{Int}
    monomial_time_dep::BitVector
    ansatz_freq_seq::SLP.InstructionSequence
    ansatz_cs_seq::SLP.InstructionSequence
    ansatz_offsets::Vector{Int} # length n + 1; variable j owns components offsets[j]:(offsets[j+1]-1)
end

# Precompute real/imag DFT matrices E_re[k+1, m+1] + i*E_im[k+1, m+1] = (1/N) * exp(-2πi k m / N)
# for k in 0:Kmax so the DFT uses real BLAS `dgemm` directly on `Float64` grids.
function _dft_matrices(Kmax::Int, N::Int)
    E_re = Matrix{Float64}(undef, Kmax + 1, N)
    E_im = Matrix{Float64}(undef, Kmax + 1, N)
    invN = 1.0 / N
    @inbounds for m in 0:(N - 1)
        E_re[1, m + 1] = invN
        E_im[1, m + 1] = 0.0
        if Kmax >= 1
            step = cis(-2π * m * invN)
            cur = step * invN
            for k in 1:Kmax
                E_re[k + 1, m + 1] = real(cur)
                E_im[k + 1, m + 1] = imag(cur)
                cur *= step
            end
        end
    end
    return E_re, E_im
end

function _base_frequency(freqs::Vector{Float64}; tol=1e-9, max_den=1000)
    ref = 0.0
    for f in freqs
        if abs(f) > tol
            ref = abs(f)
            break
        end
    end
    ref == 0.0 && throw(ArgumentError("Cannot certify a system with no nonzero harmonics."))
    g = Rational{Int}(1, 1)
    first_nz = true
    for f in freqs
        af = abs(f)
        af > tol || continue
        r = rationalize(Int, af / ref; tol)
        denominator(r) <= max_den || throw(
            ArgumentError(
                "Radii-polynomial certification requires commensurate harmonics."
            ),
        )
        g = first_nz ? r : gcd(g, r)
        first_nz = false
    end
    return ref * float(g)
end

function _extract_monomial_exprs(
    expr::Num, X::Vector{Num}, DX::Vector{Num}, t_sym::Num, rules
)
    expanded = Symbolics.expand(substitute_all(expr, rules))
    state_set = Set(unwrap.(vcat(X, DX)))
    dx_set = Set(unwrap.(DX))
    t_unwrapped = unwrap(t_sym)

    degs = Int[]
    has_vels = Bool[]
    time_deps = Bool[]
    coeffs = Num[]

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
            c_vars = Symbolics.get_variables(coeff)
            any(v -> unwrap(v) in state_set, c_vars) && throw(
                ArgumentError(
                    "certify_solutions! requires polynomial nonlinearities in the state variables.",
                ),
            )
            push!(degs, deg)
            push!(has_vels, has_dx)
            push!(time_deps, any(v -> isequal(unwrap(v), t_unwrapped), c_vars))
            push!(coeffs, coeff)
        elseif any(v -> unwrap(v) in state_set, Symbolics.get_variables(coeff))
            throw(
                ArgumentError(
                    "certify_solutions! requires polynomial nonlinearities in the state variables.",
                ),
            )
        end
    end
    return degs, has_vels, time_deps, coeffs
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

    subs_state = Dict{Num,Num}()
    for i in 1:n
        v = nvars[i]
        subs_state[d(v, t_sym, 2)] = DDX[i]
        subs_state[d(v, t_sym, 1)] = DX[i]
        subs_state[v] = X[i]
    end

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
    state_set = Set(unwrap(x) for x in X)
    for x in DX
        push!(state_set, unwrap(x))
    end
    for x in DDX
        push!(state_set, unwrap(x))
    end
    swept_set = Set(unwrap(x) for x in swept_syms)
    M_is_const = true
    M_const = zeros(Float64, n, n)
    for i in 1:n, j in 1:n
        m_sub = substitute_all(M_mat[i, j], rules)
        m_vars = Symbolics.get_variables(m_sub)
        for v in m_vars
            uv = unwrap(v)
            uv in state_set && throw(
                ArgumentError(
                    "certify_solutions! requires a state-independent mass matrix."
                ),
            )
            uv in swept_set && (M_is_const = false)
        end
    end

    sym_map_M, slp_swept_M, _ = _build_slp_sym_map(swept_syms, Num[], rules)
    M_exprs = SLP.Expression[_symbolic_to_slp(e, sym_map_M) for e in vec(M_mat)]
    M_seq = SLP.SystemSpec(M_exprs, slp_swept_M, SLP.Expression[]).eval_sequence
    if M_is_const
        m_interp = SLP.Interpreter(Vector{Float64}, M_seq)
        SLP.execute!(vec(M_const), m_interp, zeros(Float64, length(swept_syms)))
    end

    # Remaining part N = E - M * DDX (evaluated at DDX = 0)
    zero_ddx = Dict{Num,Int}(x => 0 for x in DDX)
    N_syms = Num[substitute_all(e, zero_ddx) for e in E_syms]

    # Single SLP SystemSpec for N, ∂N/∂X, ∂N/∂DX as functions of vars=[X..., DX...], params=[t, swept...]
    state_vars = Num[X..., DX...]
    tp_params = Num[t_sym, swept_syms...]
    sym_map_N, slp_state_N, slp_tp_N = _build_slp_sym_map(state_vars, tp_params, rules)
    N_exprs = SLP.Expression[_symbolic_to_slp(e, sym_map_N) for e in N_syms]
    N_jac_seq = SLP.SystemSpec(N_exprs, slp_state_N, slp_tp_N).jacobian_sequence

    # Monomial bounds packed into a single SLP eval sequence of [t, swept...]
    monomial_deg = Int[]
    monomial_time_dep = BitVector()
    monomial_coeffs = Num[]
    has_vel_nl = false
    for i in 1:n
        degs, hvs, tds, cs = _extract_monomial_exprs(N_syms[i], X, DX, t_sym, rules)
        append!(monomial_deg, degs)
        append!(monomial_time_dep, tds)
        append!(monomial_coeffs, cs)
        any(hvs) && (has_vel_nl = true)
    end
    max_deg = maximum(monomial_deg; init=1)

    sym_map_mon, slp_tp_mon, _ = _build_slp_sym_map(tp_params, Num[], Dict())
    mon_exprs = if isempty(monomial_coeffs)
        SLP.Expression[SLP.Expression(0.0)]
    else
        SLP.Expression[_symbolic_to_slp(c, sym_map_mon) for c in monomial_coeffs]
    end
    monomial_seq = SLP.SystemSpec(mon_exprs, slp_tp_mon, SLP.Expression[]).eval_sequence

    # Ansatz frequencies (of swept) and cosine/sine amplitudes (of free_syms) packed into 2 sequences
    ansatz_subs = Dict{Num,Num}(v => remove_brackets(v) for v in get_variables(eom))
    ansatz_offsets = Vector{Int}(undef, n + 1)
    freq_nums = Num[]
    cs_nums = Num[]
    ansatz_offsets[1] = 1
    for (j, xvar) in enumerate(nvars)
        comps = eom.ansatz[xvar]
        for c in comps
            push!(freq_nums, c.frequency)
            push!(cs_nums, substitute_all(c.cosine, ansatz_subs))
            push!(cs_nums, substitute_all(c.sine, ansatz_subs))
        end
        ansatz_offsets[j + 1] = length(freq_nums) + 1
    end

    sym_map_f, slp_swept_f, _ = _build_slp_sym_map(swept_syms, Num[], rules)
    freq_exprs = SLP.Expression[_symbolic_to_slp(e, sym_map_f) for e in freq_nums]
    ansatz_freq_seq =
        SLP.SystemSpec(freq_exprs, slp_swept_f, SLP.Expression[]).eval_sequence

    sym_map_cs, slp_free_cs, _ = _build_slp_sym_map(free_syms, Num[], rules)
    cs_exprs = SLP.Expression[_symbolic_to_slp(e, sym_map_cs) for e in cs_nums]
    ansatz_cs_seq = SLP.SystemSpec(cs_exprs, slp_free_cs, SLP.Expression[]).eval_sequence

    return _ODEVerifier(
        n,
        has_vel_nl,
        max_deg,
        length(swept_syms),
        length(free_syms),
        M_is_const,
        M_const,
        M_seq,
        N_jac_seq,
        monomial_seq,
        monomial_deg,
        monomial_time_dep,
        ansatz_freq_seq,
        ansatz_cs_seq,
        ansatz_offsets,
    )
end

# Per-task reusable workspace (zero interpreter / buffer reallocation across points and branches)
mutable struct _CertWorkspace
    M_interp::SLP.Interpreter{Vector{Float64}}
    N_interp::SLP.Interpreter{Vector{Float64}}
    mon_interp::SLP.Interpreter{Vector{Float64}}
    freq_interp::SLP.Interpreter{Vector{Float64}}
    cs_interp::SLP.Interpreter{Vector{Float64}}
    dft_cache::Dict{Tuple{Int,Int},Tuple{Matrix{Float64},Matrix{Float64}}}
    # Small fixed-size buffers
    x_dx::Vector{Float64}
    ddx_t::Vector{Float64}
    tp_buf::Vector{Float64}
    N_val::Vector{Float64}
    J_all::Matrix{Float64}
    M_mat::Matrix{Float64}
    C_avg::Matrix{Float64}
    K_avg::Matrix{Float64}
    freqs_buf::Vector{Float64}
    cs_buf::Vector{Float64}
    mon_buf::Vector{Float64}
    Lk_buf::Matrix{ComplexF64}
    rhs_n::Vector{ComplexF64}
    # Dynamic buffers resized lazily when (N_fft, Kmax, M_cert) grows
    grid_buf::Matrix{Float64}
    hat_re::Matrix{Float64}
    hat_im::Matrix{Float64}
    F_hat::Matrix{ComplexF64}
    Q_x::Array{ComplexF64,3}
    Q_dx::Array{ComplexF64,3}
    F_M_vec::Vector{ComplexF64}
    DF_M::Matrix{ComplexF64}
    DF_work::Matrix{ComplexF64}
    da_buf::Vector{ComplexF64}
    A_M::Matrix{ComplexF64}
    col_vec::Vector{ComplexF64}
    mapped_vec::Vector{ComplexF64}
    tail_idx::Vector{Int}
    a_bar::Matrix{ComplexF64}
    a_cur::Matrix{ComplexF64}
    a_next::Matrix{ComplexF64}
    kept_modes::BitMatrix
end

function _CertWorkspace(v::_ODEVerifier)
    n = v.n
    n_comp = v.ansatz_offsets[end] - 1
    n_mon = max(1, length(v.monomial_deg))
    return _CertWorkspace(
        SLP.Interpreter(Vector{Float64}, v.M_seq),
        SLP.Interpreter(Vector{Float64}, v.N_jac_seq),
        SLP.Interpreter(Vector{Float64}, v.monomial_seq),
        SLP.Interpreter(Vector{Float64}, v.ansatz_freq_seq),
        SLP.Interpreter(Vector{Float64}, v.ansatz_cs_seq),
        Dict{Tuple{Int,Int},Tuple{Matrix{Float64},Matrix{Float64}}}(),
        zeros(Float64, 2n),
        Vector{Float64}(undef, n),
        zeros(Float64, 1 + v.n_swept),
        Vector{Float64}(undef, n),
        Matrix{Float64}(undef, n, 2n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Vector{Float64}(undef, n_comp),
        Vector{Float64}(undef, 2 * n_comp),
        Vector{Float64}(undef, n_mon),
        Matrix{ComplexF64}(undef, n, n),
        Vector{ComplexF64}(undef, n),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Array{ComplexF64,3}(undef, 0, 0, 0),
        Array{ComplexF64,3}(undef, 0, 0, 0),
        Vector{ComplexF64}(undef, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Vector{ComplexF64}(undef, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Vector{ComplexF64}(undef, 0),
        Vector{ComplexF64}(undef, 0),
        Int[],
        Matrix{ComplexF64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        BitMatrix(undef, 0, 0),
    )
end

function _ensure_cert_buffers!(
    ws::_CertWorkspace, n::Int, M_cert::Int, Kmax::Int, N_fft::Int
)
    ncols = n + 2 * n * n
    N_fin = n * (2 * M_cert + 1)
    if size(ws.grid_buf) != (N_fft, ncols)
        ws.grid_buf = Matrix{Float64}(undef, N_fft, ncols)
    end
    if size(ws.hat_re) != (Kmax + 1, ncols)
        ws.hat_re = Matrix{Float64}(undef, Kmax + 1, ncols)
        ws.hat_im = Matrix{Float64}(undef, Kmax + 1, ncols)
    end
    if size(ws.F_hat) != (Kmax + 1, n)
        ws.F_hat = Matrix{ComplexF64}(undef, Kmax + 1, n)
        ws.Q_x = Array{ComplexF64,3}(undef, Kmax + 1, n, n)
        ws.Q_dx = Array{ComplexF64,3}(undef, Kmax + 1, n, n)
    end
    if length(ws.F_M_vec) != N_fin
        ws.F_M_vec = Vector{ComplexF64}(undef, N_fin)
        ws.DF_M = Matrix{ComplexF64}(undef, N_fin, N_fin)
        ws.DF_work = Matrix{ComplexF64}(undef, N_fin, N_fin)
        ws.da_buf = Vector{ComplexF64}(undef, N_fin)
        ws.A_M = Matrix{ComplexF64}(undef, N_fin, N_fin)
        ws.col_vec = Vector{ComplexF64}(undef, N_fin)
        ws.mapped_vec = Vector{ComplexF64}(undef, N_fin)
    end
    if size(ws.a_bar) != (M_cert + 1, n)
        ws.a_bar = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.a_cur = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.a_next = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.kept_modes = BitMatrix(undef, M_cert + 1, n)
    end
    return nothing
end

# Hermitian-symmetric mode access: stored for k >= 0; mode -k is conj(mode k).
@inline function _hmode(A::Matrix{ComplexF64}, k::Int, i::Int)
    return k >= 0 ? @inbounds(A[k + 1, i]) : conj(@inbounds(A[-k + 1, i]))
end

@inline function _hmode3(A::Array{ComplexF64,3}, k::Int, i::Int, j::Int)
    return k >= 0 ? @inbounds(A[k + 1, i, j]) : conj(@inbounds(A[-k + 1, i, j]))
end

# Matrix 1-norm: max_j sum_i |A_{ij}|
function _mat_l1_norm(A::AbstractMatrix)
    best = 0.0
    @inbounds for j in axes(A, 2)
        s = 0.0
        for i in axes(A, 1)
            s += abs(A[i, j])
        end
        s > best && (best = s)
    end
    return best
end

# Rigorous upper bound on sup_{|k| > M_cert} ||L(k)^{-1}||_1 (and optionally |k|ω ||L(k)^{-1}||_1)
function _tail_inverse_bound(
    M::Matrix{Float64},
    C::Matrix{Float64},
    K::Matrix{Float64},
    ω::Float64,
    M_cert::Int;
    weight_vel::Bool=false,
)
    n = size(M, 1)
    # Scalar n == 1 fast path (zero matrix allocations, zero LAPACK)
    if n == 1
        m11, c11, k11 = M[1, 1], C[1, 1], K[1, 1]
        if iszero(m11)
            abs(c11) < 1e-13 && return Inf
            cinv = 1.0 / abs(c11)
            μ0 = abs(k11) * cinv
            K_asym = max(M_cert + 1, ceil(Int, 2.0 * μ0 / ω) + 1)
            bound = 0.0
            for k in (M_cert + 1):K_asym
                lk = complex(k11, k * ω * c11)
                al = abs(lk)
                al < 1e-13 && return Inf
                w = weight_vel ? max(1.0, k * ω) : 1.0
                val = w / al
                val > bound && (bound = val)
            end
            asym = weight_vel ? 2.0 * cinv : 2.0 * cinv / ((K_asym + 1) * ω)
            return max(bound, asym)
        else
            abs(m11) < 1e-13 && return Inf
            minv = 1.0 / abs(m11)
            μ1 = abs(c11) * minv
            μ0 = abs(k11) * minv
            k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2.0 * μ0)) / ω) + 1
            K_asym = max(M_cert + 1, k_req)
            bound = 0.0
            for k in (M_cert + 1):K_asym
                kw = k * ω
                lk = complex(-(kw^2) * m11 + k11, kw * c11)
                al = abs(lk)
                al < 1e-13 && return Inf
                w = weight_vel ? max(1.0, kw) : 1.0
                val = w / al
                val > bound && (bound = val)
            end
            k_next = K_asym + 1
            w_asym = weight_vel ? max(1.0, k_next * ω) : 1.0
            asym = w_asym * 2.0 * minv / ((k_next * ω)^2)
            return max(bound, asym)
        end
    end

    L(k) = (-(k * ω)^2) .* M .+ (im * k * ω) .* C .+ K
    if all(iszero, M)
        minimum(svdvals(C)) < 1e-13 && return Inf
        Cinv = inv(C)
        Cinv_norm = _mat_l1_norm(Cinv)
        μ0 = _mat_l1_norm(Cinv * K)
        K_asym = max(M_cert + 1, ceil(Int, 2 * μ0 / ω) + 1)
        bound = 0.0
        for k in (M_cert + 1):K_asym
            Lk = L(k)
            minimum(svdvals(Lk)) < 1e-13 && return Inf
            w = weight_vel ? max(1.0, k * ω) : 1.0
            bound = max(bound, w * _mat_l1_norm(inv(Lk)))
        end
        asym = weight_vel ? 2 * Cinv_norm : 2 * Cinv_norm / ((K_asym + 1) * ω)
        return max(bound, asym)
    else
        minimum(svdvals(M)) < 1e-13 && return Inf
        Minv = inv(M)
        Minv_norm = _mat_l1_norm(Minv)
        μ1 = _mat_l1_norm(Minv * C)
        μ0 = _mat_l1_norm(Minv * K)
        k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2 * μ0)) / ω) + 1
        K_asym = max(M_cert + 1, k_req)
        bound = 0.0
        for k in (M_cert + 1):K_asym
            Lk = L(k)
            minimum(svdvals(Lk)) < 1e-13 && return Inf
            w = weight_vel ? max(1.0, k * ω) : 1.0
            bound = max(bound, w * _mat_l1_norm(inv(Lk)))
        end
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
        return (true, Y0 / (1.0 - Z1))
    end
    function eval_p(r::Float64)
        Δ = 0.0
        @inbounds for (p, Cp) in deg_coeffs
            Δ += p * Cp * ((a_norm + r)^(p - 1) - a_norm^(p - 1))
        end
        return A_norm * r * Δ + (Z1 - 1.0) * r + Y0
    end
    function eval_dp(r::Float64)
        dΔ = 0.0
        @inbounds for (p, Cp) in deg_coeffs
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
    eval_p(r_star) < 0.0 || return (false, Inf)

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

# Parameter-point-invariant quantities shared across all branches at a given sweep point.
struct _CertPointContext
    ω::Float64
    M_cert::Int
    Kmax::Int
    N_fft::Int
    E_dft_re::Matrix{Float64}
    E_dft_im::Matrix{Float64}
    tail_L_inv::Float64
    deg_coeffs::Vector{Pair{Int,Float64}}
    harm_ks::Vector{Int}
end

function _prepare_point_context(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    swept_vals::Vector{Float64},
    max_harmonic::Union{Nothing,Int},
    refine::Bool,
)::_CertPointContext
    n = v.n
    SLP.execute!(ws.freqs_buf, ws.freq_interp, swept_vals)
    ω = _base_frequency(ws.freqs_buf)

    n_comp = length(ws.freqs_buf)
    harm_ks = Vector{Int}(undef, n_comp)
    M0 = 0
    @inbounds for idx in 1:n_comp
        k = round(Int, ws.freqs_buf[idx] / ω)
        harm_ks[idx] = k
        ak = abs(k)
        ak > M0 && (M0 = ak)
    end

    M_cert = if isnothing(max_harmonic)
        min(25, max(3 * M0, ceil(Int, 8.0 / ω), 11))
    else
        max(max_harmonic, M0)
    end
    M_active = refine ? M_cert : M0
    Kmax = max(v.max_degree * M_active + 4, M_cert + 4)
    N_fft = max(64, 2 * Kmax + 2)
    T = 2π / ω

    dft_key = (Kmax, N_fft)
    E_dft_re, E_dft_im = if haskey(ws.dft_cache, dft_key)
        ws.dft_cache[dft_key]
    else
        E_pair = _dft_matrices(Kmax, N_fft)
        ws.dft_cache[dft_key] = E_pair
        E_pair
    end

    _ensure_cert_buffers!(ws, n, M_cert, Kmax, N_fft)

    # Evaluate mass matrix M and time-averaged linear matrices C_avg, K_avg at zero state
    if v.M_is_const
        copyto!(ws.M_mat, v.M_const)
    else
        SLP.execute!(vec(ws.M_mat), ws.M_interp, swept_vals)
    end

    fill!(ws.x_dx, 0.0)
    @inbounds for i in 1:v.n_swept
        ws.tp_buf[1 + i] = swept_vals[i]
    end
    fill!(ws.C_avg, 0.0)
    fill!(ws.K_avg, 0.0)
    J_all = ws.J_all
    @inbounds for m in 0:(N_fft - 1)
        ws.tp_buf[1] = m * T / N_fft
        SLP.execute!(ws.N_val, J_all, ws.N_interp, ws.x_dx, ws.tp_buf)
        for j in 1:n, i in 1:n
            ws.K_avg[i, j] += J_all[i, j]
            ws.C_avg[i, j] += J_all[i, n + j]
        end
    end
    invN = 1.0 / N_fft
    ws.K_avg .*= invN
    ws.C_avg .*= invN

    tail_L_inv = _tail_inverse_bound(
        ws.M_mat, ws.C_avg, ws.K_avg, ω, M_cert; weight_vel=v.has_velocity_nonlinearity
    )

    # Compute monomial coefficient l1 bounds once per parameter point
    deg_coeffs = Pair{Int,Float64}[]
    n_mon = length(v.monomial_deg)
    if n_mon > 0
        deg_map = Dict{Int,Float64}()
        any_td = any(v.monomial_time_dep)
        if !any_td
            # All nonlinear monomials are time-independent: 1 evaluation, 0 DFTs!
            ws.tp_buf[1] = 0.0
            SLP.execute!(ws.mon_buf, ws.mon_interp, ws.tp_buf)
            @inbounds for idx in 1:n_mon
                d_val = v.monomial_deg[idx]
                deg_map[d_val] = get(deg_map, d_val, 0.0) + abs(ws.mon_buf[idx])
            end
        else
            # Evaluate at all time points once for time-dependent monomials
            c_grid = Matrix{Float64}(undef, N_fft, n_mon)
            @inbounds for m in 0:(N_fft - 1)
                ws.tp_buf[1] = m * T / N_fft
                SLP.execute!(ws.mon_buf, ws.mon_interp, ws.tp_buf)
                for idx in 1:n_mon
                    c_grid[m + 1, idx] = ws.mon_buf[idx]
                end
            end
            c_hat_re = E_dft_re * c_grid
            c_hat_im = E_dft_im * c_grid
            @inbounds for idx in 1:n_mon
                c_l1 = 0.0
                v0 = complex(c_hat_re[1, idx], c_hat_im[1, idx])
                if abs(v0) > 1e-15
                    c_l1 += abs(real(v0))
                end
                for k in 1:Kmax
                    av = hypot(c_hat_re[k + 1, idx], c_hat_im[k + 1, idx])
                    av > 1e-15 && (c_l1 += 2.0 * av)
                end
                d_val = v.monomial_deg[idx]
                deg_map[d_val] = get(deg_map, d_val, 0.0) + c_l1
            end
        end
        for kv in deg_map
            push!(deg_coeffs, kv)
        end
        sort!(deg_coeffs; by=first)
    end

    return _CertPointContext(
        ω, M_cert, Kmax, N_fft, E_dft_re, E_dft_im, tail_L_inv, deg_coeffs, harm_ks
    )
end

function _assemble_fourier_system!(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    a_cur::Matrix{ComplexF64},
    ctx::_CertPointContext,
    swept_vals::Vector{Float64},
)
    n = v.n
    ω = ctx.ω
    M_cert = ctx.M_cert
    Kmax = ctx.Kmax
    N_fft = ctx.N_fft
    E_dft_re = ctx.E_dft_re
    E_dft_im = ctx.E_dft_im
    T = 2π / ω
    M_mat = ws.M_mat
    C_avg = ws.C_avg
    K_avg = ws.K_avg
    grid_buf = ws.grid_buf
    x_dx = ws.x_dx
    ddx_t = ws.ddx_t
    tp_buf = ws.tp_buf
    N_val = ws.N_val
    J_all = ws.J_all

    @inbounds for i in 1:v.n_swept
        tp_buf[1 + i] = swept_vals[i]
    end

    # Track nonzero modes k in 0:M_cert per variable to avoid scanning zeros
    max_k = 0
    @inbounds for j in 1:n, k in M_cert:-1:0
        if !iszero(a_cur[k + 1, j])
            k > max_k && (max_k = k)
            break
        end
    end

    @inbounds for m in 0:(N_fft - 1)
        tm = m * T / N_fft
        tp_buf[1] = tm
        for j in 1:n
            xv = real(a_cur[1, j])
            dxv = 0.0
            ddxv = 0.0
            for k in 1:max_k
                ak = a_cur[k + 1, j]
                iszero(ak) && continue
                # conj(E_dft[k+1, m+1]) * N_fft = exp(+i k ω tm)
                er = E_dft_re[k + 1, m + 1] * N_fft
                ei = -E_dft_im[k + 1, m + 1] * N_fft
                ar = real(ak)
                ai = imag(ak)
                re_t = ar * er - ai * ei
                im_t = ar * ei + ai * er
                kw = k * ω
                xv += 2.0 * re_t
                dxv += -2.0 * kw * im_t
                ddxv += -2.0 * (kw * kw) * re_t
            end
            x_dx[j] = xv
            x_dx[n + j] = dxv
            ddx_t[j] = ddxv
        end

        SLP.execute!(N_val, J_all, ws.N_interp, x_dx, tp_buf)
        for i in 1:n
            acc = N_val[i]
            for j in 1:n
                acc += M_mat[i, j] * ddx_t[j]
            end
            grid_buf[m + 1, i] = acc
        end
        col_x = n
        col_dx = n + n * n
        for j in 1:n, i in 1:n
            off = (j - 1) * n + i
            grid_buf[m + 1, col_x + off] = J_all[i, j] - K_avg[i, j]
            grid_buf[m + 1, col_dx + off] = J_all[i, n + j] - C_avg[i, j]
        end
    end

    # Two real BLAS dgemms compute all n + 2n^2 DFTs directly on Float64 grids
    hat_re = ws.hat_re
    hat_im = ws.hat_im
    mul!(hat_re, E_dft_re, grid_buf)
    mul!(hat_im, E_dft_im, grid_buf)
    F_hat = ws.F_hat
    Q_x = ws.Q_x
    Q_dx = ws.Q_dx

    @inbounds for i in 1:n
        v0 = complex(hat_re[1, i], hat_im[1, i])
        F_hat[1, i] = abs(v0) > 1e-15 ? complex(real(v0)) : 0.0im
        for k in 1:Kmax
            vk = complex(hat_re[k + 1, i], hat_im[k + 1, i])
            F_hat[k + 1, i] = abs(vk) > 1e-15 ? vk : 0.0im
        end
    end
    col_x = n
    col_dx = n + n * n
    @inbounds for j in 1:n, i in 1:n
        off = (j - 1) * n + i
        vx0 = complex(hat_re[1, col_x + off], hat_im[1, col_x + off])
        Q_x[1, i, j] = abs(vx0) > 1e-15 ? complex(real(vx0)) : 0.0im
        vdx0 = complex(hat_re[1, col_dx + off], hat_im[1, col_dx + off])
        Q_dx[1, i, j] = abs(vdx0) > 1e-15 ? complex(real(vdx0)) : 0.0im
        for k in 1:Kmax
            vxk = complex(hat_re[k + 1, col_x + off], hat_im[k + 1, col_x + off])
            Q_x[k + 1, i, j] = abs(vxk) > 1e-15 ? vxk : 0.0im
            vdxk = complex(hat_re[k + 1, col_dx + off], hat_im[k + 1, col_dx + off])
            Q_dx[k + 1, i, j] = abs(vdxk) > 1e-15 ? vdxk : 0.0im
        end
    end

    F_M_vec = ws.F_M_vec
    DF_M = ws.DF_M
    fill!(DF_M, 0.0im)
    @inbounds for k in (-M_cert):M_cert
        row_base = (k + M_cert) * n
        kw = k * ω
        kw2 = -(kw * kw)
        for i in 1:n
            F_M_vec[row_base + i] = _hmode(F_hat, k, i)
            for j in 1:n
                DF_M[row_base + i, row_base + j] +=
                    kw2 * M_mat[i, j] + K_avg[i, j] + im * (kw * C_avg[i, j])
            end
        end
        for l in (-M_cert):M_cert
            dk = k - l
            abs(dk) <= Kmax || continue
            col_base = (l + M_cert) * n
            lw = l * ω
            for j in 1:n, i in 1:n
                cx = _hmode3(Q_x, dk, i, j)
                cdx = _hmode3(Q_dx, dk, i, j)
                if !iszero(cx) || !iszero(cdx)
                    DF_M[row_base + i, col_base + j] += cx + (im * lw) * cdx
                end
            end
        end
    end
    return nothing
end

function _apply_newton_step!(
    a_dst::Matrix{ComplexF64},
    a_src::Matrix{ComplexF64},
    da::Vector{ComplexF64},
    step::Float64,
    n::Int,
    M_cert::Int,
)
    @inbounds for j in 1:n
        idx0 = M_cert * n + j
        val0 = real(a_src[1, j] - step * da[idx0])
        a_dst[1, j] = abs(val0) > 1e-15 ? complex(val0) : 0.0im
        for k in 1:M_cert
            idxp = (k + M_cert) * n + j
            idxm = (-k + M_cert) * n + j
            vp = a_src[k + 1, j] - step * da[idxp]
            vm = conj(a_src[k + 1, j]) - step * da[idxm]
            avg = 0.5 * (vp + conj(vm))
            a_dst[k + 1, j] = abs(avg) > 1e-15 ? avg : 0.0im
        end
    end
    return nothing
end

function _fourier_newton_refine!(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    ctx::_CertPointContext,
    swept_vals::Vector{Float64};
    maxiter::Int=15,
)::Bool
    n = v.n
    M_cert = ctx.M_cert
    N_fin = n * (2 * M_cert + 1)

    copyto!(ws.a_cur, ws.a_bar)
    _assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals)

    # Stage 1a: Lyapunov-Schmidt tail warm-start (2 frozen-kept steps)
    tail_idx = ws.tail_idx
    empty!(tail_idx)
    @inbounds for k in (-M_cert):M_cert, j in 1:n
        ws.kept_modes[abs(k) + 1, j] || push!(tail_idx, (k + M_cert) * n + j)
    end
    da = ws.da_buf
    DF_work = ws.DF_work
    if !isempty(tail_idx)
        ntail = length(tail_idx)
        F_tail = view(ws.col_vec, 1:ntail)
        DF_tail = view(DF_work, 1:ntail, 1:ntail)
        for _ in 1:2
            tail_sq = 0.0
            @inbounds for (ti, idx) in enumerate(tail_idx)
                v_i = ws.F_M_vec[idx]
                F_tail[ti] = v_i
                tail_sq += abs2(v_i)
            end
            tail_norm = sqrt(tail_sq)
            tail_norm < 1e-10 && break
            @inbounds for (cj, idx_j) in enumerate(tail_idx),
                (ci, idx_i) in enumerate(tail_idx)

                DF_tail[ci, cj] = ws.DF_M[idx_i, idx_j]
            end
            DF_tail_lu = lu!(DF_tail; check=false)
            LinearAlgebra.issuccess(DF_tail_lu) || break
            ldiv!(DF_tail_lu, F_tail)
            all(isfinite, F_tail) || break
            da_norm = sqrt(sum(abs2, F_tail))
            step = da_norm > 1.0 ? 1.0 / da_norm : 1.0
            fill!(da, 0.0im)
            @inbounds for (ti, idx) in enumerate(tail_idx)
                da[idx] = F_tail[ti]
            end
            _apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
            _assemble_fourier_system!(v, ws, ws.a_next, ctx, swept_vals)
            new_tail_norm = sqrt(sum(idx -> abs2(ws.F_M_vec[idx]), tail_idx))
            if new_tail_norm < tail_norm
                copyto!(ws.a_cur, ws.a_next)
            else
                _assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals)
                break
            end
        end
    end

    for _ in 1:maxiter
        res_norm = sqrt(sum(abs2, ws.F_M_vec))
        res_norm < 1e-10 && break
        copyto!(DF_work, ws.DF_M)
        F_lu = lu!(DF_work; check=false)
        LinearAlgebra.issuccess(F_lu) || return false
        copyto!(da, ws.F_M_vec)
        ldiv!(F_lu, da)
        all(isfinite, da) || return false
        da_norm = sqrt(sum(abs2, da))
        step = da_norm > 1.0 ? 1.0 / da_norm : 1.0

        _apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
        _assemble_fourier_system!(v, ws, ws.a_next, ctx, swept_vals)
        if sqrt(sum(abs2, ws.F_M_vec)) > 5.0 * res_norm + 1e-8
            step *= 0.5
            _apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
            _assemble_fourier_system!(v, ws, ws.a_next, ctx, swept_vals)
        end
        copyto!(ws.a_cur, ws.a_next)
        # Divergence guard: sum of |a_k| over k in -M_cert:M_cert
        @inbounds for j in 1:n
            s = abs(ws.a_cur[1, j])
            for k in 1:M_cert
                s += 2.0 * abs(ws.a_cur[k + 1, j])
            end
            s > 1e3 && return false
        end
    end

    return sqrt(sum(abs2, ws.F_M_vec)) < 1e-8
end

function _orbit_distance(a1::Matrix{ComplexF64}, a2::Matrix{ComplexF64})
    nr, nc = size(a1)
    d = 0.0
    @inbounds for j in 1:nc
        d += abs(a1[1, j] - a2[1, j])
        for k in 2:nr
            d += 2.0 * abs(a1[k, j] - a2[k, j])
        end
    end
    return d
end

function _certify_branch!(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    ctx::_CertPointContext,
    free_vals::Vector{Float64},
    swept_vals::Vector{Float64};
    refine::Bool=true,
    max_shift::Float64=0.5,
)
    n = v.n
    ω = ctx.ω
    M_cert = ctx.M_cert
    Kmax = ctx.Kmax
    N_fin = n * (2 * M_cert + 1)

    isfinite(ctx.tail_L_inv) || return (false, Inf, Inf)

    # 1. Reconstruct Fourier candidate a_bar from ansatz amplitudes
    SLP.execute!(ws.cs_buf, ws.cs_interp, free_vals)
    fill!(ws.a_bar, 0.0im)
    fill!(ws.kept_modes, false)
    @inbounds for j in 1:n
        lo = v.ansatz_offsets[j]
        hi = v.ansatz_offsets[j + 1] - 1
        for idx in lo:hi
            k = ctx.harm_ks[idx]
            c = ws.cs_buf[2 * idx - 1]
            s = ws.cs_buf[2 * idx]
            ak = abs(k)
            ws.kept_modes[ak + 1, j] = true
            if k == 0
                ws.a_bar[1, j] += c
            elseif k > 0
                ws.a_bar[k + 1, j] += complex(0.5 * c, -0.5 * s)
            else
                ws.a_bar[ak + 1, j] += complex(0.5 * c, 0.5 * s)
            end
        end
    end

    # 2. Assemble (and optionally refine via algebraic Fourier-Newton)
    if refine
        conv = _fourier_newton_refine!(v, ws, ctx, swept_vals)
        conv || return (false, Inf, Inf)
        kept_diff_sq = 0.0
        kept_base_sq = 0.0
        @inbounds for j in 1:n
            if ws.kept_modes[1, j]
                v0 = ws.a_bar[1, j]
                v1 = ws.a_cur[1, j]
                kept_diff_sq += abs2(v1 - v0)
                kept_base_sq += abs2(v0)
            end
            for k in 1:M_cert
                ws.kept_modes[k + 1, j] || continue
                v0 = ws.a_bar[k + 1, j]
                v1 = ws.a_cur[k + 1, j]
                kept_diff_sq += 2.0 * abs2(v1 - v0)
                kept_base_sq += 2.0 * abs2(v0)
            end
        end
        shift_kept = sqrt(kept_diff_sq) / max(sqrt(kept_base_sq), 1e-12)
        shift_kept < max_shift || return (false, Inf, Inf)
    else
        copyto!(ws.a_cur, ws.a_bar)
        _assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals)
    end

    # 3. Invert DF_M via LU into ws.A_M
    F_lu = lu!(ws.DF_M; check=false)
    LinearAlgebra.issuccess(F_lu) || return (false, Inf, Inf)
    A_M = ws.A_M
    fill!(A_M, 0.0im)
    @inbounds for i in 1:N_fin
        A_M[i, i] = 1.0 + 0.0im
    end
    ldiv!(F_lu, A_M)
    all(isfinite, A_M) || return (false, Inf, Inf)

    has_vel = v.has_velocity_nonlinearity
    M_mat = ws.M_mat
    C_avg = ws.C_avg
    K_avg = ws.K_avg
    F_hat = ws.F_hat
    Q_x = ws.Q_x
    Q_dx = ws.Q_dx

    # 4. Y0 = ||A F(a_cert)||
    AF_fin = ws.mapped_vec
    mul!(AF_fin, A_M, ws.F_M_vec)
    Y0_fin = 0.0
    @inbounds for k in (-M_cert):M_cert
        wk = has_vel ? max(1.0, abs(k) * ω) : 1.0
        base = (k + M_cert) * n
        for i in 1:n
            Y0_fin += wk * abs(AF_fin[base + i])
        end
    end

    Y0_tail = 0.0
    if n == 1
        m11, c11, k11 = M_mat[1, 1], C_avg[1, 1], K_avg[1, 1]
        @inbounds for k in (M_cert + 1):Kmax
            fk = F_hat[k + 1, 1]
            iszero(fk) && continue
            kw = k * ω
            lk = complex(-(kw * kw) * m11 + k11, kw * c11)
            al = abs(lk)
            al < 1e-13 && return (false, Inf, Inf)
            wk = has_vel ? max(1.0, kw) : 1.0
            # Both +k and -k contribute equally by conjugate symmetry
            Y0_tail += 2.0 * wk * (abs(fk) / al)
        end
    else
        Lk_buf = ws.Lk_buf
        rhs_n = ws.rhs_n
        @inbounds for k in (-Kmax):Kmax
            abs(k) <= M_cert && continue
            nz = false
            for i in 1:n
                fi = _hmode(F_hat, k, i)
                rhs_n[i] = fi
                nz |= !iszero(fi)
            end
            nz || continue
            kw = k * ω
            kw2 = -(kw * kw)
            for j in 1:n, i in 1:n
                Lk_buf[i, j] = kw2 * M_mat[i, j] + K_avg[i, j] + im * (kw * C_avg[i, j])
            end
            L_lu = lu!(Lk_buf; check=false)
            LinearAlgebra.issuccess(L_lu) || return (false, Inf, Inf)
            ldiv!(L_lu, rhs_n)
            wk = has_vel ? max(1.0, abs(k) * ω) : 1.0
            s = 0.0
            for i in 1:n
                s += abs(rhs_n[i])
            end
            Y0_tail += wk * s
        end
    end
    Y0 = Y0_fin + Y0_tail

    # 5. Z1 = max(Z1_f2t, Z1_t2f + Z1_t2t)
    Z1_f2t = 0.0
    if n == 1
        m11, c11, k11 = M_mat[1, 1], C_avg[1, 1], K_avg[1, 1]
        @inbounds for l in (-M_cert):M_cert
            col_norm = 0.0
            wl = has_vel ? max(1.0, abs(l) * ω) : 1.0
            lw = l * ω
            for k in (-Kmax):Kmax
                abs(k) <= M_cert && continue
                dk = k - l
                abs(dk) <= Kmax || continue
                c = _hmode3(Q_x, dk, 1, 1) + (im * lw) * _hmode3(Q_dx, dk, 1, 1)
                iszero(c) && continue
                kw = k * ω
                lk = complex(-(kw * kw) * m11 + k11, kw * c11)
                wk = has_vel ? max(1.0, abs(k) * ω) : 1.0
                col_norm += wk * (abs(c) / abs(lk)) / wl
            end
            col_norm > Z1_f2t && (Z1_f2t = col_norm)
        end
    else
        Lk_buf = ws.Lk_buf
        rhs_n = ws.rhs_n
        @inbounds for l in (-M_cert):M_cert
            wl = has_vel ? max(1.0, abs(l) * ω) : 1.0
            lw = l * ω
            for j in 1:n
                col_norm = 0.0
                for k in (-Kmax):Kmax
                    abs(k) <= M_cert && continue
                    dk = k - l
                    abs(dk) <= Kmax || continue
                    nz = false
                    for i in 1:n
                        val = _hmode3(Q_x, dk, i, j) + (im * lw) * _hmode3(Q_dx, dk, i, j)
                        rhs_n[i] = val
                        nz |= !iszero(val)
                    end
                    nz || continue
                    kw = k * ω
                    kw2 = -(kw * kw)
                    for jj in 1:n, ii in 1:n
                        Lk_buf[ii, jj] =
                            kw2 * M_mat[ii, jj] + K_avg[ii, jj] + im * (kw * C_avg[ii, jj])
                    end
                    L_lu = lu!(Lk_buf; check=false)
                    LinearAlgebra.issuccess(L_lu) || return (false, Inf, Inf)
                    ldiv!(L_lu, rhs_n)
                    wk = has_vel ? max(1.0, abs(k) * ω) : 1.0
                    s = 0.0
                    for i in 1:n
                        s += abs(rhs_n[i])
                    end
                    col_norm += wk * s / wl
                end
                col_norm > Z1_f2t && (Z1_f2t = col_norm)
            end
        end
    end

    Z1_t2f = 0.0
    col_vec = ws.col_vec
    mapped = ws.mapped_vec
    L_lim = M_cert + Kmax
    @inbounds for l in (-L_lim):L_lim
        abs(l) <= M_cert && continue
        wl = has_vel ? max(1.0, abs(l) * ω) : 1.0
        lw = l * ω
        for j in 1:n
            fill!(col_vec, 0.0im)
            has_nz = false
            for k in (-M_cert):M_cert
                dk = k - l
                abs(dk) <= Kmax || continue
                base = (k + M_cert) * n
                for i in 1:n
                    c = _hmode3(Q_x, dk, i, j) + (im * lw) * _hmode3(Q_dx, dk, i, j)
                    if !iszero(c)
                        col_vec[base + i] = c
                        has_nz = true
                    end
                end
            end
            has_nz || continue
            mul!(mapped, A_M, col_vec)
            s = 0.0
            for k in (-M_cert):M_cert
                wk = has_vel ? max(1.0, abs(k) * ω) : 1.0
                base = (k + M_cert) * n
                for i in 1:n
                    s += wk * abs(mapped[base + i]) / wl
                end
            end
            s > Z1_t2f && (Z1_t2f = s)
        end
    end

    Q_norm = 0.0
    @inbounds for j in 1:n
        s = 0.0
        for i in 1:n
            s += abs(Q_x[1, i, j])
            for k in 1:Kmax
                s += 2.0 * abs(Q_x[k + 1, i, j])
            end
            if has_vel
                s += abs(Q_dx[1, i, j])
                for k in 1:Kmax
                    s += 2.0 * abs(Q_dx[k + 1, i, j])
                end
            else
                # Check if Q_dx has any nonzero entry
                if !iszero(Q_dx[1, i, j])
                    return (false, Inf, Inf)
                end
                for k in 1:Kmax
                    iszero(Q_dx[k + 1, i, j]) || return (false, Inf, Inf)
                end
            end
        end
        s > Q_norm && (Q_norm = s)
    end
    Z1_t2t = ctx.tail_L_inv * Q_norm
    Z1 = max(Z1_f2t, Z1_t2f + Z1_t2t)

    # 6. ||A|| in weighted l^1 -> unweighted l^1
    A_M_norm = 0.0
    @inbounds for col in 1:N_fin
        s = 0.0
        for k in (-M_cert):M_cert
            wk = has_vel ? max(1.0, abs(k) * ω) : 1.0
            base = (k + M_cert) * n
            for i in 1:n
                s += wk * abs(A_M[base + i, col])
            end
        end
        s > A_M_norm && (A_M_norm = s)
    end
    A_norm = max(A_M_norm, ctx.tail_L_inv)

    # 7. ||a_cert||_X and radii polynomial
    a_norm = 0.0
    @inbounds for j in 1:n
        a_norm += abs(ws.a_cur[1, j])
        for k in 1:M_cert
            wk = has_vel ? max(1.0, k * ω) : 1.0
            a_norm += 2.0 * wk * abs(ws.a_cur[k + 1, j])
        end
    end

    ok, r_ref = _solve_radii_polynomial(Y0, Z1, A_norm, a_norm, ctx.deg_coeffs)
    ok || return (false, Inf, Inf)

    refine_dist = _orbit_distance(ws.a_cur, ws.a_bar)
    return (true, refine_dist + r_ref, refine_dist)
end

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

function _filter_hb_physical_chunk!(
    verifier::_ODEVerifier,
    solutions::Array{Vector{Vector{S}},D},
    phys_class::Array{BitVector,D},
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    n_branches::Int,
    lo::Int,
    hi::Int,
) where {D,S,P}
    cart = CartesianIndices(solutions)
    ws = _CertWorkspace(verifier)
    swept_vals = Vector{Float64}(undef, n_pars)
    free_vals = Vector{Float64}(undef, n_vars + n_pars)
    point_verified = BitVector(undef, n_branches)
    certified_orbits = Tuple{Int,Matrix{ComplexF64},Float64}[]

    for lin in lo:hi
        idx = cart[lin]
        phys_idx = phys_class[lin]
        any(phys_idx) || continue
        @inbounds for i in 1:n_pars
            swept_vals[i] = Float64(real(pars[i][idx[i]]))
            free_vals[n_vars + i] = swept_vals[i]
        end

        ctx = try
            _prepare_point_context(verifier, ws, swept_vals, nothing, true)
        catch e
            e isa ArgumentError && continue
            rethrow()
        end

        empty!(certified_orbits)
        fill!(point_verified, false)
        sols_idx = solutions[lin]
        for b in 1:n_branches
            phys_idx[b] || continue
            sol_b = sols_idx[b]
            @inbounds for j in 1:n_vars
                free_vals[j] = Float64(real(sol_b[j]))
            end
            ok, _, ref_dist = _certify_branch!(
                verifier, ws, ctx, free_vals, swept_vals; refine=true
            )
            if ok
                dup = 0
                for ci in eachindex(certified_orbits)
                    if _orbit_distance(certified_orbits[ci][2], ws.a_cur) < 1e-4
                        dup = ci
                        break
                    end
                end
                if dup == 0
                    push!(certified_orbits, (b, copy(ws.a_cur), ref_dist))
                    point_verified[b] = true
                elseif ref_dist < certified_orbits[dup][3]
                    old_b = certified_orbits[dup][1]
                    point_verified[old_b] = false
                    certified_orbits[dup] = (b, copy(ws.a_cur), ref_dist)
                    point_verified[b] = true
                end
            end
        end
        phys_idx .&= point_verified
    end
    return nothing
end

function _filter_hb_physical!(res::Result)
    verifier = _try_build_ode_verifier(res)
    isnothing(verifier) && return nothing

    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    phys_class = res.classes["physical"]
    n_branches = branch_count(res)
    n_pts = length(res.solutions)
    nt = min(Threads.nthreads(), n_pts)

    if nt <= 1
        _filter_hb_physical_chunk!(
            verifier, res.solutions, phys_class, pars, n_vars, n_pars, n_branches, 1, n_pts
        )
    else
        chunk = cld(n_pts, nt)
        Threads.@threads for tid in 1:nt
            lo = (tid - 1) * chunk + 1
            hi = min(tid * chunk, n_pts)
            lo <= hi && _filter_hb_physical_chunk!(
                verifier,
                res.solutions,
                phys_class,
                pars,
                n_vars,
                n_pars,
                n_branches,
                lo,
                hi,
            )
        end
    end
    return nothing
end

function _certify_solutions_chunk!(
    verifier::_ODEVerifier,
    solutions::Array{Vector{Vector{S}},D},
    verified::Array{BitVector,D},
    radii::Array{Vector{Float64},D},
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    n_branches::Int,
    max_harmonic::Union{Nothing,Int},
    refine::Bool,
    im_tol::Float64,
    lo::Int,
    hi::Int,
) where {D,S,P}
    cart = CartesianIndices(solutions)
    ws = _CertWorkspace(verifier)
    swept_vals = Vector{Float64}(undef, n_pars)
    free_vals = Vector{Float64}(undef, n_vars + n_pars)
    certified_orbits = Tuple{Int,Matrix{ComplexF64},Float64}[]

    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            swept_vals[i] = Float64(real(pars[i][idx[i]]))
            free_vals[n_vars + i] = swept_vals[i]
        end

        ctx = _prepare_point_context(verifier, ws, swept_vals, max_harmonic, refine)
        empty!(certified_orbits)
        sols_idx = solutions[lin]
        ver_idx = verified[lin]
        rad_idx = radii[lin]

        for b in 1:n_branches
            sol = sols_idx[b]
            if !_is_physical(sol; im_tol)
                ver_idx[b] = false
                rad_idx[b] = NaN
                continue
            end
            @inbounds for j in 1:n_vars
                free_vals[j] = Float64(real(sol[j]))
            end
            ok, r, ref_dist = _certify_branch!(
                verifier, ws, ctx, free_vals, swept_vals; refine
            )
            if ok
                dup = 0
                for ci in eachindex(certified_orbits)
                    if _orbit_distance(certified_orbits[ci][2], ws.a_cur) < 1e-4
                        dup = ci
                        break
                    end
                end
                if dup == 0
                    push!(certified_orbits, (b, copy(ws.a_cur), ref_dist))
                    ver_idx[b] = true
                    rad_idx[b] = r
                elseif ref_dist < certified_orbits[dup][3]
                    old_b = certified_orbits[dup][1]
                    ver_idx[old_b] = false
                    rad_idx[old_b] = Inf
                    certified_orbits[dup] = (b, copy(ws.a_cur), ref_dist)
                    ver_idx[b] = true
                    rad_idx[b] = r
                else
                    ver_idx[b] = false
                    rad_idx[b] = Inf
                end
            else
                ver_idx[b] = false
                rad_idx[b] = Inf
            end
        end
    end
    return nothing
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
function certify_solutions!(
    res::Result{D,S}; max_harmonic::Union{Nothing,Int}=nothing, refine::Bool=true
) where {D,S}
    verifier = _build_ode_verifier(res)
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    n_branches = branch_count(res)
    n_pts = length(res.solutions)
    im_tol::Float64 = IM_TOL

    verified = _similar(BitVector, res)
    radii = [fill(NaN, n_branches) for _ in CartesianIndices(res.solutions)]
    nt = min(Threads.nthreads(), n_pts)

    if nt <= 1
        _certify_solutions_chunk!(
            verifier,
            res.solutions,
            verified,
            radii,
            pars,
            n_vars,
            n_pars,
            n_branches,
            max_harmonic,
            refine,
            im_tol,
            1,
            n_pts,
        )
    else
        chunk = cld(n_pts, nt)
        Threads.@threads for tid in 1:nt
            lo = (tid - 1) * chunk + 1
            hi = min(tid * chunk, n_pts)
            lo <= hi && _certify_solutions_chunk!(
                verifier,
                res.solutions,
                verified,
                radii,
                pars,
                n_vars,
                n_pars,
                n_branches,
                max_harmonic,
                refine,
                im_tol,
                lo,
                hi,
            )
        end
    end

    res.classes["verified"] = verified
    return radii
end
