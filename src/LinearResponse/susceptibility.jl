"""
$(TYPEDEF)

The frame in which [`get_susceptibility`](@ref) and [`get_noise_spectrum`](@ref) evaluate the
response to a probe at frequency `Ω`, see [`HarmonicFrame`](@ref) and [`LabFrame`](@ref).
"""
abstract type ResponseFrame end

"""
$(TYPEDEF)

The frame of the harmonic equations: a probe at `Ω` is detuned by `Ω` from the harmonic of
the probed variable. For equations without a harmonic ansatz, such as mean-field equations,
this is the frame the equations are written in and coincides with [`LabFrame`](@ref).
Only defined for a variable with a single harmonic.
"""
struct HarmonicFrame <: ResponseFrame end

"""
$(TYPEDEF)

The frame of the natural equations: a probe at `Ω` is detuned by `Ω - ωₖ` from each harmonic
`ωₖ` of the probed variable, and the responses of all harmonics add up at `Ω`.
"""
struct LabFrame <: ResponseFrame end

"""
$(TYPEDSIGNATURES)

The quadrature pairs `(cos, sin)` and the zero harmonics through which `var` is probed, as
indices into `hvs`. `var` is either a natural variable, probed through all its harmonics, or
a harmonic variable, probed through its own harmonic.
"""
function probed_quadratures(hvs::Vector{HarmonicVariable}, var::Num)
    name = remove_brackets(var)
    own = filter(hv -> isequal(remove_brackets(hv.symbol), name), hvs)
    selected = if isempty(own)
        findall(hv -> isequal(remove_brackets(hv.natural_variable), name), hvs)
    else
        findall(hvs) do hv
            return isequal(hv.natural_variable, only(own).natural_variable) &&
                   isequal(hv.ω, only(own).ω)
        end
    end
    isempty(selected) &&
        error("$var is neither a natural nor a harmonic variable of the system.")
    kinds = (CosineQuadrature, SineQuadrature, ZeroHarmonic)
    all(i -> hvs[i].kind in kinds, selected) || error(
        "$var has a harmonic that is not a pair of quadratures or a zero harmonic, such as \
        the frequency of a limit cycle, so its response to a probe is undefined.",
    )
    cosines = filter(i -> hvs[i].kind == CosineQuadrature, selected)
    pairs = map(cosines) do c
        sines = filter(selected) do i
            return hvs[i].kind == SineQuadrature && isequal(hvs[i].ω, hvs[c].ω)
        end
        length(sines) == 1 || error("No single sine quadrature for $(hvs[c].symbol).")
        return (c, only(sines))
    end
    count(i -> hvs[i].kind == SineQuadrature, selected) == length(pairs) ||
        error("A sine quadrature of $var has no cosine quadrature.")
    zero_harmonics = filter(i -> hvs[i].kind == ZeroHarmonic, selected)
    return pairs, zero_harmonics
end

"""
$(TYPEDSIGNATURES)

The response `χ(Ω)` of the variable `var` to a weak force at frequency `Ω` on its equations,
for each steady state in the class `class` on `branch` of `res`. The force is added to the
right-hand side of the harmonic equations, linearised around the steady state as
`J₂ δü + J₁ δu̇ + J₀ δu = f`, whose derivatives are the ones that decide stability. The response is therefore exact for harmonic
equations of any order, for Krylov-Bogoliubov equations and for mean-field equations alike.
For mean-field equations, `ȧ = … + ξ`, the force is the input `ξ` of input-output theory.

Time dependences go as `e^{-iΩt}`. A quadrature pair `(u, v)` of harmonic `ω` describes the
complex amplitude `z = u + i v` of `Re[z e^{-iωt}]`, and of `⟨a⟩ = aᵣ + i aᵢ` for mean-field
equations. A probe detuned by `δ` drives it as `χ(δ) = z / ξ_z`, and a zero harmonic `u`
as `χ(δ) = u / ξ_u`. The detuning `δ` is set by `frame`, see [`ResponseFrame`](@ref).

# Arguments
- `res`: the [`Result`](@ref HarmonicSteadyState.Result) to evaluate.
- `var`: a natural variable, or a harmonic variable to probe a single harmonic.
- `branch`: a branch index, or a vector with the branch at each point of the sweep, as
  returned by `follow_branch`.
- `frame`: [`LabFrame`](@ref) (default) or [`HarmonicFrame`](@ref).

# Keyword arguments
- `Ω_range`: the probe frequencies.
- `class="stable"`: the class of steady states to evaluate; other points are `NaN`.

# Returns
A complex array of size `(length(Ω_range), size(res)...)`.

# Example
Transmission past a cavity mode `a` coupled at rate `κ_ext`, in dB:
```julia
χ = get_susceptibility(result, aᵣ, 1; Ω_range)
S21 = 20 .* log10.(abs.(1 .- κ_ext / 2 .* χ))
```
"""
function get_susceptibility(
    res::Result{D,S,P},
    var::Num,
    branch,
    frame::ResponseFrame=LabFrame();
    Ω_range,
    class::String="stable",
) where {D,S,P}
    hvs = var_harmonics(res)
    pairs, zero_harmonics = probed_quadratures(hvs, var)
    frame isa HarmonicFrame &&
        length(pairs) + length(zero_harmonics) > 1 &&
        error("$var has several harmonics, so it has no single harmonic frame.")
    probe, readout, harmonics = probe_vectors(res, hvs, pairs, zero_harmonics)
    J0, J1, J2 = derivative_matrices(res)

    χ = fill(complex(P(NaN)), length(Ω_range), size(res.solutions)...)
    for i in CartesianIndices(res.solutions)
        b = branch isa Integer ? branch : branch[i]
        res.classes[class][i][b] || continue
        vals = get_variable_solutions(res; branch=b, index=i)
        δs = detunings(frame, Ω_range, harmonics(vals))
        M = (J0(vals), J1(vals), J2(vals))
        χ[:, i] = sum(transfer(M, readout, probe, δs); dims=2)
    end
    return χ
end

"""
$(TYPEDSIGNATURES)

The power spectral density of the variable `var` when white noise acts on its equations, for
each steady state in the class `class` on `branch` of `res`. Besides the direct response
[`get_susceptibility`](@ref), noise at the mirror frequency of each quadrature pair is
converted to `Ω` by the steady state. The two add up incoherently. For a variable with
several harmonics, noise converted between different harmonics is not included.

Arguments and keyword arguments are those of [`get_susceptibility`](@ref).

# Returns
A real array of size `(length(Ω_range), size(res)...)`, `NaN` outside `class`.
"""
function get_noise_spectrum(
    res::Result{D,S,P},
    var::Num,
    branch,
    frame::ResponseFrame=LabFrame();
    Ω_range,
    class::String="stable",
) where {D,S,P}
    hvs = var_harmonics(res)
    pairs, zero_harmonics = probed_quadratures(hvs, var)
    frame isa HarmonicFrame &&
        length(pairs) + length(zero_harmonics) > 1 &&
        error("$var has several harmonics, so it has no single harmonic frame.")
    probe, readout, harmonics = probe_vectors(res, hvs, pairs, zero_harmonics)
    # the mirror frequency drives the conjugate amplitude u - i v of each pair
    np = length(pairs)
    probe = [probe conj.(probe[:, 1:np])]
    readout = [readout; readout[1:np, :]]
    J0, J1, J2 = derivative_matrices(res)

    psd = fill(P(NaN), length(Ω_range), size(res.solutions)...)
    for i in CartesianIndices(res.solutions)
        b = branch isa Integer ? branch : branch[i]
        res.classes[class][i][b] || continue
        vals = get_variable_solutions(res; branch=b, index=i)
        δs = detunings(frame, Ω_range, harmonics(vals))
        M = (J0(vals), J1(vals), J2(vals))
        r = transfer(M, readout, probe, [δs δs[:, 1:np]])
        direct = abs2.(sum(r[:, 1:(end - np)]; dims=2))
        psd[:, i] = direct .+ sum(abs2, r[:, (end - np + 1):end]; dims=2)
    end
    return psd
end

"The harmonic variables of `res`, in the order of its variables."
function var_harmonics(res::Result)
    hvs = HarmonicSteadyState._harmonic_equation(res, "compute a linear response").variables
    any(hv -> hv.kind == LimitCycleFrequency, hvs) &&
        error("The linear response of a limit cycle is not implemented.")
    return hvs
end

"""
$(TYPEDSIGNATURES)

The derivatives `J₀`, `J₁` and `J₂` of the harmonic equations of `res` by the harmonic
variables and their first and second slow-time derivatives, compiled as functions of
`[variables..., swept parameters...]`. `J₂` vanishes unless the equations keep the second
slow-time derivatives.
"""
function derivative_matrices(res::Result)
    eom = HarmonicSteadyState._harmonic_equation(res, "compute a linear response")
    return map(0:2) do order
        return HarmonicSteadyState.compile_matrix(
            HarmonicSteadyState._get_J_matrix(eom; order),
            HarmonicSteadyState._free_symbols(res);
            rules=res.fixed_parameters,
        )
    end
end

"""
$(TYPEDSIGNATURES)

The probe vectors (columns), the readout vectors (rows) and the compiled harmonic frequencies
of the quadrature pairs `pairs` and zero harmonics `zero_harmonics`, one for each.
"""
function probe_vectors(res::Result, hvs, pairs, zero_harmonics)
    n, k = length(hvs), length(pairs) + length(zero_harmonics)
    probe = zeros(ComplexF64, n, k)
    readout = zeros(ComplexF64, k, n)
    for (p, (c, q)) in enumerate(pairs)
        probe[c, p], probe[q, p] = 1, -im
        readout[p, c], readout[p, q] = 1 / 2, im / 2
    end
    for (p, z) in enumerate(zero_harmonics)
        probe[z, length(pairs) + p] = 1
        readout[length(pairs) + p, z] = 1
    end
    ωs = Num[[hvs[c].ω for (c, _) in pairs]; zeros(Num, length(zero_harmonics))]
    compiled = HarmonicSteadyState.compile_matrix(
        reshape(ωs, :, 1),
        HarmonicSteadyState._free_symbols(res);
        rules=res.fixed_parameters,
    )
    harmonics(vals) = real.(vec(compiled(vals)))
    return probe, readout, harmonics
end

"The detuning from each harmonic `ωs` of each probe frequency in `Ω_range`, in `frame`."
detunings(::LabFrame, Ω_range, ωs) = [Ω - ω for Ω in Ω_range, ω in ωs]
detunings(::HarmonicFrame, Ω_range, ωs) = [Ω for Ω in Ω_range, _ in ωs]

"""
$(TYPEDSIGNATURES)

The responses `readout[k, :] ⋅ (s² J₂ + s J₁ + J₀)⁻¹ probe[:, k]` at `s = -i δs[j, k]`, of the
linearised harmonic equations with derivatives `M = (J₀, J₁, J₂)` to the forces `probe`.
"""
function transfer(M, readout, probe, δs)
    J0, J1, J2 = M
    return [
        transpose(view(readout, k, :)) *
        ((-δs[j, k]^2 * J2 - im * δs[j, k] * J1 + J0) \ view(probe, :, k)) for
        j in axes(δs, 1), k in axes(δs, 2)
    ]
end
