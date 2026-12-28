# Zero-dependency outward-rounded IEEE-754 interval arithmetic, max-heap, and n-D Krawczyk
# operator for Solver 2 (`ContractiveReduction`).

struct Iv
    lo::Float64
    hi::Float64
end

@inline Iv(x::Real) = Iv(Float64(x), Float64(x))
@inline _iv_mid(a::Iv)::Float64 = 0.5 * (a.lo + a.hi)
@inline _iv_wid(a::Iv)::Float64 = a.hi - a.lo
@inline function _iv_rad(a::Iv)::Float64
    m = _iv_mid(a)
    return max(0.0, nextfloat(max(m - a.lo, a.hi - m)))
end
@inline _iv_in(x::Real, a::Iv)::Bool = (a.lo <= x <= a.hi)
@inline _iv_overlap(a::Iv, b::Iv)::Bool = (a.lo <= b.hi) && (b.lo <= a.hi)
@inline _iv_intersect(a::Iv, b::Iv)::Iv = Iv(max(a.lo, b.lo), min(a.hi, b.hi))
@inline _iv_isempty(a::Iv)::Bool = a.lo > a.hi
@inline _iv_interior_subset(a::Iv, b::Iv)::Bool = (b.lo < a.lo && a.hi < b.hi)
@inline _iv_abs_max(a::Iv)::Float64 = max(abs(a.lo), abs(a.hi))

@noinline _iv_bloat(lo::Float64, hi::Float64)::Iv = Iv(prevfloat(lo), nextfloat(hi))

@inline Base.:+(a::Iv, b::Iv) = _iv_bloat(a.lo + b.lo, a.hi + b.hi)
@inline Base.:-(a::Iv, b::Iv) = _iv_bloat(a.lo - b.hi, a.hi - b.lo)
@inline Base.:-(a::Iv) = Iv(-a.hi, -a.lo)
@inline Base.:+(a::Iv, c::Float64) = _iv_bloat(a.lo + c, a.hi + c)
@inline Base.:+(c::Float64, a::Iv) = a + c
@inline Base.:-(a::Iv, c::Float64) = _iv_bloat(a.lo - c, a.hi - c)
@inline Base.:-(c::Float64, a::Iv) = _iv_bloat(c - a.hi, c - a.lo)
@inline Base.:*(c::Float64, a::Iv) =
    c >= 0.0 ? _iv_bloat(c * a.lo, c * a.hi) : _iv_bloat(c * a.hi, c * a.lo)
@inline Base.:*(a::Iv, c::Float64) = c * a

@noinline function Base.:*(a::Iv, b::Iv)::Iv
    p1 = a.lo * b.lo
    p2 = a.lo * b.hi
    p3 = a.hi * b.lo
    p4 = a.hi * b.hi
    return _iv_bloat(min(p1, p2, p3, p4), max(p1, p2, p3, p4))
end

@noinline function _iv_sqr(a::Iv)::Iv
    if a.lo <= 0.0 <= a.hi
        return Iv(0.0, nextfloat(max(a.lo * a.lo, a.hi * a.hi)))
    else
        p1 = a.lo * a.lo
        p2 = a.hi * a.hi
        return Iv(max(0.0, prevfloat(min(p1, p2))), nextfloat(max(p1, p2)))
    end
end

@noinline function _iv_pow(a::Iv, n::Int)::Iv
    n == 0 && return Iv(1.0)
    n == 1 && return a
    n == 2 && return _iv_sqr(a)
    if iseven(n)
        return _iv_pow(_iv_sqr(a), n >>> 1)
    else
        return a * _iv_pow(_iv_sqr(a), n >>> 1)
    end
end

@noinline function _iv_inv(a::Iv)::Iv
    (a.lo > 0.0 || a.hi < 0.0) || error("Interval division by zero")
    return _iv_bloat(1.0 / a.hi, 1.0 / a.lo)
end

Base.:/(a::Iv, b::Iv) = a * _iv_inv(b)

@noinline function _iv_cos(x::Float64)::Iv
    y = cos(x)
    return Iv(max(-1.0, prevfloat(prevfloat(y))), min(1.0, nextfloat(nextfloat(y))))
end

@noinline function _iv_sin(x::Float64)::Iv
    y = sin(x)
    return Iv(max(-1.0, prevfloat(prevfloat(y))), min(1.0, nextfloat(nextfloat(y))))
end

@noinline function _iv_sqrt_nonneg(a::Iv)::Iv
    lo = a.lo <= 0.0 ? 0.0 : max(0.0, prevfloat(sqrt(a.lo)))
    hi = a.hi <= 0.0 ? 0.0 : nextfloat(sqrt(a.hi))
    return Iv(lo, hi)
end

# Outward-rounded Frobenius norm upper bound ||M||_2 <= ||M||_F (zero LAPACK backward error)
function _iv_frob_hi(M::AbstractMatrix{Float64})::Float64
    acc = Iv(0.0)
    @inbounds for x in M
        acc = acc + _iv_sqr(Iv(x))
    end
    return acc.hi <= 0.0 ? 0.0 : nextfloat(sqrt(acc.hi))
end

function _iv_vec_norm_hi(v::AbstractVector{Float64})::Float64
    acc = Iv(0.0)
    @inbounds for x in v
        acc = acc + _iv_sqr(Iv(x))
    end
    return acc.hi <= 0.0 ? 0.0 : nextfloat(sqrt(acc.hi))
end

# Rigorous outward-rounded upper bound on ||M^{-1}||_2 <= ||M^{-1}||_F for small d <= 3 blocks.
# Returns (bound, ok::Bool).
function _iv_small_inv_norm_hi(M::Matrix{Float64})::Tuple{Float64,Bool}
    d = size(M, 1)
    if d == 2
        a, b, c, e = Iv(M[1, 1]), Iv(M[1, 2]), Iv(M[2, 1]), Iv(M[2, 2])
        detM = a * e - b * c
        (detM.lo <= 0.0 && detM.hi >= 0.0) && return Inf, false
        frob2 = (_iv_sqr(a) + _iv_sqr(b) + _iv_sqr(c) + _iv_sqr(e)) / _iv_sqr(detM)
        isfinite(frob2.hi) || return Inf, false
        return nextfloat(sqrt(frob2.hi)), true
    elseif d == 3
        m = Iv[Iv(M[i, j]) for i in 1:3, j in 1:3]
        c11 = m[2, 2] * m[3, 3] - m[2, 3] * m[3, 2]
        c12 = -(m[2, 1] * m[3, 3] - m[2, 3] * m[3, 1])
        c13 = m[2, 1] * m[3, 2] - m[2, 2] * m[3, 1]
        c21 = -(m[1, 2] * m[3, 3] - m[1, 3] * m[3, 2])
        c22 = m[1, 1] * m[3, 3] - m[1, 3] * m[3, 1]
        c23 = -(m[1, 1] * m[3, 2] - m[1, 2] * m[3, 1])
        c31 = m[1, 2] * m[2, 3] - m[1, 3] * m[2, 2]
        c32 = -(m[1, 1] * m[2, 3] - m[1, 3] * m[2, 1])
        c33 = m[1, 1] * m[2, 2] - m[1, 2] * m[2, 1]
        detM = m[1, 1] * c11 + m[1, 2] * c12 + m[1, 3] * c13
        (detM.lo <= 0.0 && detM.hi >= 0.0) && return Inf, false
        frob2 =
            (
                _iv_sqr(c11) +
                _iv_sqr(c12) +
                _iv_sqr(c13) +
                _iv_sqr(c21) +
                _iv_sqr(c22) +
                _iv_sqr(c23) +
                _iv_sqr(c31) +
                _iv_sqr(c32) +
                _iv_sqr(c33)
            ) / _iv_sqr(detM)
        isfinite(frob2.hi) || return Inf, false
        return nextfloat(sqrt(frob2.hi)), true
    end
    return Inf, false
end

# ---------------------------------------------------------------------------
# Lightweight Binary Max-Heap (widest-box priority queue, zero DataStructures dep)
# ---------------------------------------------------------------------------

struct _BoxHeap{T}
    keys::Vector{Float64}
    vals::Vector{T}
end

_BoxHeap{T}() where {T} = _BoxHeap{T}(Float64[], T[])
Base.isempty(h::_BoxHeap) = isempty(h.keys)
Base.length(h::_BoxHeap) = length(h.keys)

function _heap_push!(h::_BoxHeap{T}, key::Float64, val::T)::Nothing where {T}
    push!(h.keys, key)
    push!(h.vals, val)
    i = length(h.keys)
    @inbounds while i > 1
        p = i >>> 1
        h.keys[p] >= h.keys[i] && break
        h.keys[p], h.keys[i] = h.keys[i], h.keys[p]
        h.vals[p], h.vals[i] = h.vals[i], h.vals[p]
        i = p
    end
    return nothing
end

function _heap_pop!(h::_BoxHeap{T})::T where {T}
    n = length(h.keys)
    top_v = h.vals[1]
    if n == 1
        pop!(h.keys)
        pop!(h.vals)
        return top_v
    end
    h.keys[1] = pop!(h.keys)
    h.vals[1] = pop!(h.vals)
    n -= 1
    i = 1
    @inbounds while true
        l = i << 1
        r = l + 1
        best = i
        l <= n && h.keys[l] > h.keys[best] && (best = l)
        r <= n && h.keys[r] > h.keys[best] && (best = r)
        best == i && break
        h.keys[i], h.keys[best] = h.keys[best], h.keys[i]
        h.vals[i], h.vals[best] = h.vals[best], h.vals[i]
        i = best
    end
    return top_v
end

# ---------------------------------------------------------------------------
# Outward-Rounded n-D Krawczyk Operator
# Returns: 0 = excluded, 1 = certified unique root in interior, -1 = undecided
# (also tightens `box` in-place via intersection K(box) ∩ box!)
# ---------------------------------------------------------------------------

function _krawczyk_nd!(
    box::Vector{Iv}, x0::Vector{Float64}, F0::Vector{Iv}, DF_iv::Matrix{Iv}
)::Int
    n = length(box)
    DF_mid = Matrix{Float64}(undef, n, n)
    @inbounds for j in 1:n, i in 1:n
        DF_mid[i, j] = _iv_mid(DF_iv[i, j])
    end
    F_lu = lu!(DF_mid; check=false)
    LinearAlgebra.issuccess(F_lu) || return -1
    # Compute approximate inverse Y = DF_mid^{-1}
    Y = Matrix{Float64}(LinearAlgebra.I, n, n)
    ldiv!(F_lu, Y)
    all(isfinite, Y) || return -1

    # K(X) = x0 - Y * F(x0) + (I - Y * DF(X)) * (X - x0)
    dx = Vector{Iv}(undef, n)
    @inbounds for i in 1:n
        dx[i] = box[i] - x0[i]
    end

    K = Vector{Iv}(undef, n)
    all_interior = true
    @inbounds for i in 1:n
        # - (Y * F0)[i]
        s = Iv(x0[i])
        for k in 1:n
            yik = Y[i, k]
            yik != 0.0 && (s = s - yik * F0[k])
        end
        # + ((I - Y * DF_iv) * dx)[i]
        for j in 1:n
            m_ij = i == j ? Iv(1.0) : Iv(0.0)
            for k in 1:n
                yik = Y[i, k]
                yik != 0.0 && (m_ij = m_ij - yik * DF_iv[k, j])
            end
            s = s + m_ij * dx[j]
        end
        K[i] = s
        (isnan(s.lo) || isnan(s.hi)) && return -1
        inter = _iv_intersect(box[i], s)
        _iv_isempty(inter) && return 0
        if !_iv_interior_subset(s, box[i])
            all_interior = false
        end
    end
    if all_interior
        @inbounds for i in 1:n
            box[i] = K[i]
        end
        return 1
    end
    @inbounds for i in 1:n
        box[i] = _iv_intersect(box[i], K[i])
    end
    return -1
end

# ---------------------------------------------------------------------------
# Fast Safeguarded Newton + Outward-Rounded Verification for Cubic Duffing h(r)
# ---------------------------------------------------------------------------

@inline _h_duff_iv(r::Iv, δ::Float64, γ::Float64, β::Float64) =
    r * (_iv_sqr(Iv(δ) + β * r) + _iv_sqr(Iv(γ)))
@inline _h_duff_f64(r::Float64, δ::Float64, γ::Float64, β::Float64) =
    r * ((δ + β * r)^2 + γ^2)
@inline _dh_duff_f64(r::Float64, δ::Float64, γ::Float64, β::Float64) =
    3.0 * β^2 * r^2 + 4.0 * δ * β * r + δ^2 + γ^2

function _invert_h_rigorous(
    δ::Float64,
    γ::Float64,
    β::Float64,
    y::Float64,
    a::Float64,
    b::Float64,
    increasing::Bool,
    find_lo::Bool,
)::Float64
    a >= b && return a
    if increasing
        if find_lo
            _h_duff_iv(Iv(a), δ, γ, β).lo >= y && return a
            _h_duff_iv(Iv(b), δ, γ, β).hi <= y && return b
        else
            _h_duff_iv(Iv(b), δ, γ, β).hi <= y && return b
            _h_duff_iv(Iv(a), δ, γ, β).lo >= y && return a
        end
    else
        if find_lo
            _h_duff_iv(Iv(a), δ, γ, β).hi <= y && return a
            _h_duff_iv(Iv(b), δ, γ, β).lo >= y && return b
        else
            _h_duff_iv(Iv(b), δ, γ, β).lo >= y && return b
            _h_duff_iv(Iv(a), δ, γ, β).hi <= y && return a
        end
    end

    lo = a
    hi = b
    r = 0.5 * (a + b)
    for _ in 1:30
        f = _h_duff_f64(r, δ, γ, β) - y
        if (f < 0.0) == increasing
            lo = r
        else
            hi = r
        end
        (hi - lo) <= 4.0 * eps(max(1.0, abs(r))) && break
        df = _dh_duff_f64(r, δ, γ, β)
        rn = abs(df) > 1e-18 ? (r - f / df) : 0.5 * (lo + hi)
        r = (lo < rn < hi) ? rn : 0.5 * (lo + hi)
    end

    if increasing
        if find_lo
            cand = max(a, prevfloat(prevfloat(lo)))
            for _ in 1:6
                _h_duff_iv(Iv(cand), δ, γ, β).hi <= y && return cand
                cand = max(a, prevfloat(cand))
            end
            la = a
            lb = min(b, hi)
            for _ in 1:64
                m = 0.5 * (la + lb)
                (m == la || m == lb) && break
                _h_duff_iv(Iv(m), δ, γ, β).hi <= y ? (la = m) : (lb = m)
            end
            return la
        else
            cand = min(b, nextfloat(nextfloat(hi)))
            for _ in 1:6
                _h_duff_iv(Iv(cand), δ, γ, β).lo >= y && return cand
                cand = min(b, nextfloat(cand))
            end
            la = max(a, lo)
            lb = b
            for _ in 1:64
                m = 0.5 * (la + lb)
                (m == la || m == lb) && break
                _h_duff_iv(Iv(m), δ, γ, β).lo >= y ? (lb = m) : (la = m)
            end
            return lb
        end
    else
        if find_lo
            cand = max(a, prevfloat(prevfloat(lo)))
            for _ in 1:6
                _h_duff_iv(Iv(cand), δ, γ, β).lo >= y && return cand
                cand = max(a, prevfloat(cand))
            end
            la = a
            lb = min(b, hi)
            for _ in 1:64
                m = 0.5 * (la + lb)
                (m == la || m == lb) && break
                _h_duff_iv(Iv(m), δ, γ, β).lo >= y ? (la = m) : (lb = m)
            end
            return la
        else
            cand = min(b, nextfloat(nextfloat(hi)))
            for _ in 1:6
                _h_duff_iv(Iv(cand), δ, γ, β).hi <= y && return cand
                cand = min(b, nextfloat(cand))
            end
            la = max(a, lo)
            lb = b
            for _ in 1:64
                m = 0.5 * (la + lb)
                (m == la || m == lb) && break
                _h_duff_iv(Iv(m), δ, γ, β).hi <= y ? (lb = m) : (la = m)
            end
            return lb
        end
    end
end
