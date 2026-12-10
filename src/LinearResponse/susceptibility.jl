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
    own = findfirst(hv -> isequal(remove_brackets(hv.symbol), remove_brackets(var)), hvs)
    natural =
        isnothing(own) ? remove_brackets(var) : remove_brackets(hvs[own].natural_variable)
    harmonic = isnothing(own) ? nothing : hvs[own].ω
    selected = findall(hvs) do hv
        return isequal(remove_brackets(hv.natural_variable), natural) &&
               (isnothing(harmonic) || isequal(hv.ω, harmonic))
    end
    isempty(selected) &&
        error("$var is neither a natural nor a harmonic variable of the system.")
    any(i -> hvs[i].kind == Unassigned, selected) && error(
        "$var is not part of a harmonic ansatz, so its response to a probe is undefined.",
    )
    pairs = map(filter(i -> hvs[i].kind == CosineQuadrature, selected)) do c
        q = findfirst(selected) do i
            return hvs[i].kind == SineQuadrature && isequal(hvs[i].ω, hvs[c].ω)
        end
        isnothing(q) && error("No sine quadrature found for $(hvs[c].symbol).")
        return (c, selected[q])
    end
    zero_harmonics = filter(i -> hvs[i].kind == ZeroHarmonic, selected)
    return pairs, zero_harmonics
end

"""
$(TYPEDSIGNATURES)

The response `χ(Ω)` of the variable `var` to a weak probe at frequency `Ω` that acts on its
equations, for each steady state in the class `class` on `branch` of `res`. The probe enters
the slow flow additively, `u̇ = J u + ξ`, and `χ` is evaluated from the
[`stability_spectrum`](@ref HarmonicSteadyState.stability_spectrum), so it holds for harmonic
equations of any order and for mean-field equations alike.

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
    pairs, zero_harmonics = probed_quadratures(var_harmonics(res), var)
    frame isa HarmonicFrame &&
        length(pairs) + length(zero_harmonics) > 1 &&
        error("$var has several harmonics, so it has no single rotating frame.")
    probe, readout, harmonics = probe_vectors(res, pairs, zero_harmonics)
    spectrum = stability_spectrum(res)

    χ = fill(complex(P(NaN)), length(Ω_range), size(res.solutions)...)
    for i in CartesianIndices(res.solutions)
        b = branch isa Integer ? branch : branch[i]
        res.classes[class][i][b] || continue
        vals = get_variable_solutions(res; branch=b, index=i)
        ωs = harmonics(vals)
        for (j, Ω) in enumerate(Ω_range)
            δs = frame isa LabFrame ? Ω .- ωs : fill(Ω, length(ωs))
            χ[j, i] = sum(transfer(spectrum, vals, readout, probe, δs))
        end
    end
    return χ
end

"""
$(TYPEDSIGNATURES)

The power spectral density of the variable `var` when white noise acts on its equations, for
each steady state in the class `class` on `branch` of `res`. Besides the direct response
[`get_susceptibility`](@ref), noise at the mirror frequency of each quadrature pair is
converted to `Ω` by the steady state. The two add up incoherently.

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
    pairs, zero_harmonics = probed_quadratures(var_harmonics(res), var)
    frame isa HarmonicFrame &&
        length(pairs) + length(zero_harmonics) > 1 &&
        error("$var has several harmonics, so it has no single rotating frame.")
    probe, readout, harmonics = probe_vectors(res, pairs, zero_harmonics)
    # the mirror frequency drives the conjugate amplitude u - i v of each pair
    mirror = conj.(probe[:, 1:length(pairs)])
    spectrum = stability_spectrum(res)

    psd = fill(P(NaN), length(Ω_range), size(res.solutions)...)
    for i in CartesianIndices(res.solutions)
        b = branch isa Integer ? branch : branch[i]
        res.classes[class][i][b] || continue
        vals = get_variable_solutions(res; branch=b, index=i)
        ωs = harmonics(vals)
        for (j, Ω) in enumerate(Ω_range)
            δs = frame isa LabFrame ? Ω .- ωs : fill(Ω, length(ωs))
            direct = abs2(sum(transfer(spectrum, vals, readout, probe, δs)))
            converted = transfer(
                spectrum, vals, readout[1:length(pairs), :], mirror, δs[1:length(pairs)]
            )
            psd[j, i] = direct + sum(abs2, converted; init=zero(P))
        end
    end
    return psd
end

"The harmonic variables of `res`, in the order of its variables."
function var_harmonics(res::Result)
    return HarmonicSteadyState._harmonic_equation(res, "compute a linear response").variables
end

"""
$(TYPEDSIGNATURES)

The probe vectors (columns), the readout vectors (rows) and the compiled harmonic frequencies
of the quadrature pairs `pairs` and zero harmonics `zero_harmonics`, one for each.
"""
function probe_vectors(res::Result, pairs, zero_harmonics)
    hvs = var_harmonics(res)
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

"""
$(TYPEDSIGNATURES)

The responses `readout[k, :] ⋅ T(i δₖ) probe[:, k]` of the steady state `vals`, with
`T(s) = (s - J)⁻¹` the transfer function of the slow flow and `s = -i δₖ`.
"""
function transfer(spectrum::FirstOrderSpectrum, vals, readout, probe, δs)
    F = eigen(spectrum.jacobian(vals))
    left = readout * F.vectors
    right = F.vectors \ probe
    return map(eachindex(δs)) do k
        return sum(
            m -> left[k, m] * right[m, k] / (-im * δs[k] - F.values[m]), eachindex(F.values)
        )
    end
end

"""
$(TYPEDSIGNATURES)

The same for harmonic equations that keep the second slow-time derivatives,
`J₂ ü + J₁ u̇ + J₀ u = J₁ ξ`, with `T(s) = (s² J₂ + s J₁ + J₀)⁻¹ J₁`. This reduces to the
first-order transfer function when `J₂ = 0`.
"""
function transfer(spectrum::SecondOrderSpectrum, vals, readout, probe, δs)
    J0, J1, J2 = spectrum.J0(vals), spectrum.J1(vals), spectrum.J2(vals)
    return map(eachindex(δs)) do k
        s = -im * δs[k]
        return transpose(readout[k, :]) * ((s^2 * J2 + s * J1 + J0) \ (J1 * probe[:, k]))
    end
end
