"""
Compile the Jacobian from `prob`, inserting `fixed_parameters`.
Returns a function that takes a vector of variables and `swept_parameters` to give the Jacobian.
The order of the vector is first the variables, then the swept parameters.
For LC variables called "hopf", the Jacobian is already compiled.
For Type stability the function is wrapped in a FunctionWrapper.

The Jacobian is evaluated implicitly, see [`get_implicit_Jacobian`](@ref), or with `backend`
if one is given, see [`get_ad_Jacobian`](@ref). Neither reads `eom.jacobian`, the Jacobian of
the system rearranged so the derivatives stand alone on one side. All three give the same
matrix at a steady state, but the rearrangement inverts the mass matrix symbolically and the
result is compiled as one expression:

| system                   | rearranged | implicit | first call | per call    |
|:-------------------------|-----------:|---------:|-----------:|------------:|
| Duffing                  |    181     |    69    | 0.02/0.13s | 0.17/1.18µs |
| two-tone Duffing         |   1632     |   340    | 0.10/0.13s | 0.60/2.38µs |
| two-tone, `η*x^2*d(x,t)` | 366698     |  1036    | 583/0.12s  | 610/5.9µs   |

Nonlinear damping over several harmonics blows the rearranged expression up by two orders of
magnitude, and LLVM then needs ten minutes on the first call. The implicit route pays a small
dense solve per call instead, which costs about a microsecond on the systems where the
rearranged Jacobian was cheap and wins outright everywhere else.
"""
function _compile_Jacobian(
    eom::HarmonicEquation,
    soltype::DataType,
    swept::OrderedDict,
    fixed::OrderedDict;
    backend=nothing,
)::JacobianFunction(soltype)
    sym_order = _free_symbols(eom, swept)
    compiled_J = if any(hv -> hv.kind == LimitCycleFrequency, eom.variables)
        eom.jacobian # already a compiled gauge-fixed function, see LimitCycles
    elseif isnothing(backend)
        get_implicit_Jacobian(eom; sym_order, rules=fixed)
    else
        get_ad_Jacobian(eom; sym_order, rules=fixed, backend)
    end
    return JacobianFunction(soltype)(compiled_J)
end

"""
Take a matrix containing symbolic variables `variables` and keys of `fixed_parameters`.
Substitute the values according to `fixed_parameters` and compile into a function that takes
numerical arguments in the order set in `variables`.
"""
function compile_matrix(
    mat::Matrix{Num}, variables::Vector{Num}; rules=Dict()
)::RuntimeGeneratedFunction
    J = substitute_all.(mat, Ref(rules)) # Ref makes sure only mat is broadcasted
    # `cse` shares repeated subexpressions across the whole matrix, which is what the entries
    # of a Jacobian mostly are. It cuts the LLVM compile on the first call by 2-3x on larger
    # systems and the per-call cost by about a tenth, to the last bit of the same result.
    jacfunc = Symbolics.build_function(J, variables; expression=Val(false), cse=true)
    return jacfunc isa Tuple ? jacfunc[1] : jacfunc
end

function compute_and_compile_Jacobian(
    equations::Vector{Num},
    variables::Vector{Num},
    soltype::DataType,
    swept::AbstractDict,
    fixed::AbstractDict,
)::JacobianFunction(soltype)
    subs = Num[variables..., keys(swept)...]
    # jac = Symbolics.jacobian(equations, variables)
    jac = get_Jacobian(equations, variables)
    return JacobianFunction(soltype)(compile_matrix(jac, subs; rules=fixed))
end

function _free_symbols(eom::HarmonicEquation, swept::OrderedDict)::Vector{Num}
    return cat(declare_variables(eom), collect(keys(swept)); dims=1)
end

"""
Code follows for an implicit treatment of the Jacobian. Usually we rearrange the linear response
equations to have time-derivatives on one side. This may be extremely costly. Implicit evaluation
means only solving the equations AFTER numerical values have been plugged in, giving a constant
time cost per run.
"""

# # TODO COMPILE THIS?
"""
$(TYPEDSIGNATURES)

Construct a function for the Jacobian of `eom` using `rules=Dict()`.

Necessary matrix inversions are only performed AFTER substituting numerical values at each call,
avoiding huge symbolic operations.

Returns a function `f(soln::OrderedDict{Num,T})::Matrix{T}`.
"""
function get_implicit_Jacobian(eom::HarmonicEquation; sym_order, rules=Dict())
    J0c = compile_matrix(_get_J_matrix(eom; order=0), sym_order; rules)
    J1c = compile_matrix(_get_J_matrix(eom; order=1), sym_order; rules)
    function jacfunc(vals::Vector)
        # Both blocks are freshly allocated by their compiled functions, so factorising and
        # solving in place is safe and cuts the per-call cost sevenfold over `-inv(J1)*J0`.
        J1 = real.(J1c(vals))
        J0 = J0c(vals)
        # `check=false` to match `inv`/`\`: solution arrays are NaN-padded, and a Jacobian
        # at a padded entry has to come back NaN rather than throw.
        ldiv!(lu!(J1; check=false), J0)
        return J0 .= .-J0
    end
    return jacfunc
end

"Compile the harmonic equations as `f([u..., u̇..., swept...])`, the residual the Jacobian blocks are the derivatives of."
function _compile_residual(eom::HarmonicEquation, sym_order::Vector{Num}; rules=Dict())
    T = get_independent_variables(eom)[1]
    vars = get_variables(eom)
    n = length(vars)
    dsyms = [declare_variable("__du" * string(i)) for i in 1:n]
    subs = merge(Dict(d(vars, T, 1) .=> dsyms), Dict(vars .=> remove_brackets.(vars)))
    R = Num[
        substitute_all(Symbolics.expand_derivatives(eq.lhs - eq.rhs), subs) for
        eq in eom.equations
    ]
    R = substitute_all.(R, Ref(rules))
    args = Num[sym_order[1:n]..., dsyms..., sym_order[(n + 1):end]...]
    f = Symbolics.build_function(R, args; expression=Val(false), cse=true)
    return (f isa Tuple ? f[1] : f), n
end

_split(o) = vcat(real.(o), imag.(o))

"""
$(TYPEDSIGNATURES)

Construct a function for the Jacobian of `eom`, differentiating the harmonic equations with
`backend` rather than symbolically.

`backend` is an ADTypes backend such as `AutoForwardDiff()`; load the differentiation package
it names to make it available. Both this and [`get_implicit_Jacobian`](@ref) solve for the
derivatives only once the parameters have values, so they agree at every steady state.

Returns a function `f(vals::Vector)::Matrix`.
"""
function get_ad_Jacobian(eom::HarmonicEquation; sym_order, rules=Dict(), backend)
    f, n = _compile_residual(eom, sym_order; rules)

    # The harmonic equations are polynomial, hence holomorphic, so a perturbation along the
    # real axis already carries the full complex derivative. Differentiating that and splitting
    # the result into real and imaginary parts keeps every backend on the real inputs they all
    # accept, while still admitting the complex solutions the Jacobian is evaluated at.
    gu(a, c) = _split(f(vcat(complex.(a, c[1]), zeros(Complex{eltype(a)}, n), c[2])))
    gd(b, c) = _split(f(vcat(c[1], complex.(b, zeros(length(b))), c[2])))

    # No `prepare_jacobian`: `classify_solutions` evaluates the Jacobian under `Threads.@threads`,
    # and a preparation object holds buffers the backend writes into, so sharing one across
    # threads races and silently misclassifies the odd solution.
    function jacfunc(vals::Vector)
        u = ComplexF64.(vals[1:n])
        rest = ComplexF64.(vals[(n + 1):end])
        M0 = DifferentiationInterface.jacobian(
            gu, backend, real.(u), Constant((imag.(u), rest))
        )
        M1 = DifferentiationInterface.jacobian(gd, backend, zeros(n), Constant((u, rest)))
        J0 = complex.(M0[1:n, :], M0[(n + 1):(2n), :])
        J1 = M1[1:n, :] # real part: the mass matrix has no imaginary component
        # `check=false` to match the implicit route: solution arrays are NaN-padded, and a
        # Jacobian at a padded entry has to come back NaN rather than throw.
        ldiv!(lu!(J1; check=false), J0)
        return J0 .= .-J0
    end
    return jacfunc
end

"""
$(TYPEDEF)

The stability spectrum of a steady state of harmonic equations that are first order in the
slow time: the eigenvalues of the Jacobian `jacobian`. These are the harmonic equations of
a system that is itself first order, which carry no approximation, and those derived with
the usual slow flow, which drops the second slow-time derivatives. The latter are reliable
only for eigenvalues small next to the harmonic frequencies, see [`SecondOrderSpectrum`](@ref).

# Fields
$(TYPEDFIELDS)
"""
struct FirstOrderSpectrum{F}
    "The Jacobian, called on `[variables..., swept parameters...]`."
    jacobian::F
end

(s::FirstOrderSpectrum)(vals::Vector) = eigvals(real.(s.jacobian(vals)))

"""
$(TYPEDSIGNATURES)

The eigenvalues of `spectrum` at `vals` with the perturbations `δu` of the harmonic variables
that belong to them, as a `LinearAlgebra.Eigen`. Each eigenvector has unit length.
"""
eigenmodes(s::FirstOrderSpectrum, vals::Vector) = eigen(s.jacobian(vals))

"""
$(TYPEDEF)

The stability spectrum of a steady state of harmonic equations that keep the second
slow-time derivatives of the harmonic variables, `J₂ ü + J₁ u̇ + G(u) = 0`. Linearising
around the steady state gives the quadratic eigenvalue problem

```math
\\left(λ^2 J_2 + λ J_1 + J_0\\right) δ\\mathbf{u} = 0 \\,,
```

which is Hill's method restricted to the harmonics of the ansatz. The first-order slow flow
solves `(λ J₁ + J₀) δu = 0` instead, so it misjudges the stability whenever an eigenvalue is
comparable to a harmonic frequency, and adding harmonics does not cure it.

The quadratic problem holds each Floquet exponent several times, shifted along the imaginary
axis by multiples of the spacing `Δ` of the frequencies `±ωₖ` of the ansatz (`2ω` for
`[ω, 3ω]`, `ω` for `[ω, 2ω, 3ω]`). Only the copy nearest the real axis is resolved by all
harmonics; the others reach past the highest harmonic, and their real parts can be wrong, to
the point of a spurious instability. The spectrum therefore keeps one eigenvalue for each
Floquet exponent of the natural equations, `exponents` in total (two per second-order and one
per first-order variable), taken in order of `|Im λ|`. A conjugate pair `a ± ib` near the
edge of the strip, `b > Δ/4`, is either two exponents, of a complex pair of Floquet
multipliers, or a single one seen from both sides, with `b = Δ/2`: a real multiplier,
negative over the copy period `2π/Δ`. Exponents are defined modulo `iΔ` throughout.
Truncation moves the latter off `Δ/2`, so the two are told apart by their eigenvectors
instead: a real multiplier has a real Floquet solution, whose frequencies in the lab frame lie
symmetrically about zero, while those of a complex pair centre on its frequency of
oscillation. The member with `Im λ < 0` is dropped if the mean lab-frame frequency of the
pair, weighted by the eigenvector, lies within `EDGE_SYMMETRY * Δ` of zero. A complex pair
oscillating slower than that is merged too, a sliver next to the collision of the multipliers
that the ansatz does not resolve. These eigenvalues converge to
the Floquet exponents of the periodic orbit as harmonics are added.

`Δ` is decided from the symbolic harmonics, as a rational multiple `spacing` of the harmonic
of the variable `reference`. Harmonics without a rational ratio, such as those of two independent drives,
repeat no exponent within the ansatz, and `spacing` is infinite.

The problem is solved as the generalised eigenproblem of its companion pencil, so `J₂` may
be singular: variables whose equations of motion are first order contribute infinite
eigenvalues, which are dropped, as are those numerically indistinguishable from infinity.

# Fields
$(TYPEDFIELDS)
"""
struct SecondOrderSpectrum{G0,G1,G2,H}
    "The derivative `J₀` of the harmonic equations by the harmonic variables, called on `[variables..., swept parameters...]`."
    J0::G0
    "The coefficient `J₁` of the first slow-time derivatives."
    J1::G1
    "The coefficient `J₂` of the second slow-time derivatives."
    J2::G2
    "The frequency of the harmonic of each variable, `0` for a zero harmonic, as an `n×1` matrix."
    harmonics::H
    "The variable whose harmonic is the unit of `spacing`."
    reference::Int
    "The spacing `Δ` of the copies of an exponent in units of the reference harmonic."
    spacing::Rational{Int}
    "The cosine and sine quadratures of each harmonic, as pairs of variable indices."
    quadratures::Vector{Tuple{Int,Int}}
    "The variables of zero harmonics."
    zero_harmonics::Vector{Int}
    "The number of Floquet exponents, the orders of the natural equations summed."
    exponents::Int
end

"Largest denominator of a ratio of harmonic frequencies that counts as commensurate."
const MAX_DENOMINATOR = 1000

"""
$(TYPEDSIGNATURES)

The reference variable and the spacing of the copies of a Floquet exponent, in units of its
harmonic, for the symbolic harmonic frequencies `harmonics` (`0` for a zero harmonic): the
greatest common divisor of the differences between the frequencies `±ωₖ`. The spacing is
infinite for zero harmonics alone and for frequencies without a rational ratio.
"""
function copy_spacing(harmonics::Vector{Num})
    reference = findfirst(!iszero, harmonics)
    isnothing(reference) && return 1, 1//0
    ratios = map(
        h -> Symbolics.value(Symbolics.simplify(h / harmonics[reference])), harmonics
    )
    all(r -> r isa Real, ratios) || return reference, 1//0
    # a numeric ratio counts as rational only with a small denominator
    rational = Rational{Int}[rationalize(Int, r; tol=1e-10) for r in ratios]
    all(r -> denominator(r) <= MAX_DENOMINATOR, rational) || return reference, 1//0
    hill = unique(vcat(rational, -rational))
    gaps = [abs(a - b) for a in hill for b in hill if a != b]
    return reference, reduce(gcd, gaps)
end

"""
$(TYPEDSIGNATURES)

The companion pencil `(A, B)` of `spectrum` at `vals`, whose generalised eigenvectors
`[δu; λ δu]` linearise the quadratic eigenvalue problem.
"""
function companion_pencil(s::SecondOrderSpectrum, vals::Vector)
    J0 = real.(s.J0(vals))
    J1 = real.(s.J1(vals))
    J2 = real.(s.J2(vals))
    n = size(J0, 1)
    A = [zeros(n, n) LinearAlgebra.I; -J0 -J1]
    B = [LinearAlgebra.I zeros(n, n); zeros(n, n) J2]
    return A, B
end

"""
$(TYPEDSIGNATURES)

The mean frequency in the lab frame of the perturbation `δu` with eigenvalue `λ`, weighted by
its power, for the harmonic frequencies `ωs` of the variables. A quadrature pair `(δuₖ, δvₖ)`
oscillates at `Im λ ± ωₖ` with amplitudes `|δuₖ ∓ i δvₖ| / 2`.
"""
function lab_frequency(s::SecondOrderSpectrum, λ::Number, δu::AbstractVector, ωs::Vector)
    power = sum(i -> abs2(δu[i]), s.zero_harmonics; init=0.0)
    moment = 0.0
    for (c, q) in s.quadratures
        up, down = abs2(δu[c] - im * δu[q]) / 4, abs2(δu[c] + im * δu[q]) / 4
        power += up + down
        moment += (up - down) * ωs[c]
    end
    return imag(λ) + moment / power
end

"""
$(TYPEDSIGNATURES)

The indices of the eigenvalues `F.values` of the companion pencil `(A, B)` of `spectrum` at
`vals` that represent its Floquet exponents, one for each, see [`SecondOrderSpectrum`](@ref).
Eigenvalues beyond `‖A‖ / (√ε ‖B‖)` stem from a numerically singular `J₂` and count as
infinite.
"""
function principal_exponents(
    s::SecondOrderSpectrum, F::LinearAlgebra.GeneralizedEigen, A, B, vals::Vector
)
    λs = F.values
    ωs = vec(real.(s.harmonics(vals)))
    Δ = s.spacing * abs(ωs[s.reference])
    n = size(A, 1) ÷ 2
    cutoff = LinearAlgebra.norm(A) / (sqrt(eps()) * LinearAlgebra.norm(B))
    finite = filter(j -> abs(λs[j]) < cutoff, eachindex(λs))
    # in order of |Im λ|, upper members of conjugate pairs first
    order = sort(finite; by=j -> (abs(imag(λs[j])), -imag(λs[j])))
    # the lower member of a conjugate pair near the edge with a real Floquet solution
    function edge(j)
        imag(λs[j]) < -Δ / 4 || return false
        f = lab_frequency(s, λs[j], view(F.vectors, 1:n, j), ωs)
        return abs(f) < EDGE_SYMMETRY * Δ
    end
    kept = filter(!edge, order)
    length(kept) < s.exponents && @warn(
        "Only $(length(kept)) eigenvalues of the quadratic eigenvalue problem represent " *
            "$(s.exponents) Floquet exponents at $vals; J₂ may be numerically singular.",
        maxlog=1
    )
    return first(kept, s.exponents)
end

"""
Bound on the mean lab-frame frequency, in units of `Δ`, of a conjugate pair that is a single
Floquet exponent. Truncation leaves the real Floquet solutions of odd ansätze below `1e-3`,
while complex pairs sit at their frequency of oscillation.
"""
const EDGE_SYMMETRY = 1e-2

(s::SecondOrderSpectrum)(vals::Vector) = eigenmodes(s, vals).values

function eigenmodes(s::SecondOrderSpectrum, vals::Vector)
    A, B = companion_pencil(s, vals)
    F = eigen(A, B)
    kept = principal_exponents(s, F, A, B, vals)
    V = F.vectors[1:(size(A, 1) ÷ 2), kept] # the δu block
    foreach(LinearAlgebra.normalize!, eachcol(V))
    return LinearAlgebra.Eigen(F.values[kept], V)
end

function get_implicit_Jacobian(p::SteadyStateProblem)
    eom = _harmonic_equation(p, "compile an implicit Jacobian")
    return get_implicit_Jacobian(eom; sym_order=_free_symbols(p), rules=p.fixed_parameters)
end

# for implicit evaluation, the numerical values precede the rearrangement
# for limit cycles, the zero eigenvalue causes the rearrangement to fail -> filter it out
# THIS SETS ALL DERIVATIVES TO ZERO - assumes use for steady states
# `order=2` is the coefficient of the second slow-time derivatives, which the harmonic
# equations keep only when derived with a slow flow of `degree=3`; it is zero otherwise
function _get_J_matrix(eom::HarmonicEquation; order=0)
    order > 2 && error("Cannot get a J matrix of order > 2 from the harmonic equations.\n
                       These are by definition missing higher derivatives")

    vars_simp = Dict([var => remove_brackets(var) for var in get_variables(eom)])
    T = get_independent_variables(eom)[1]
    # J = Symbolics.jacobian(eom.equations, d(get_variables(eom), T, order))
    J = get_Jacobian(eom.equations, d(get_variables(eom), T, order))

    return Symbolics.expand_derivatives.(substitute_all(J, vars_simp)) # a symbolic matrix to be compiled
end

# ∨ this is atm a temporary duplicate code from HarmonicBalance
" Get the Jacobian of a set of equations `eqs` with respect to the variables `vars`. "
function get_Jacobian(eqs::Vector{Num}, vars::Vector{Num})::Matrix{Num}
    length(eqs) == length(vars) || error("Jacobians are only defined for square systems!")
    M = Matrix{Num}(undef, length(vars), length(vars))

    for idx in CartesianIndices(M)
        M[idx] = Symbolics.expand_derivatives(d(eqs[idx[1]], vars[idx[2]]))
    end
    return M
end # TODO should replace with Symbolics.jacobian

function get_Jacobian(eqs::Vector{Symbolics.Equation}, vars::Vector{Num})::Matrix{Num}
    expr = Num[getfield(eq, :lhs) - getfield(eq, :rhs) for eq in eqs]
    return get_Jacobian(expr, vars)
end
