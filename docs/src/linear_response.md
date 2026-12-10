# Linear response

A steady state responds to a weak probe at frequency ``\Omega`` through the linearised
equations of motion around it. HarmonicSteadyState.jl computes this response from the
derivatives of the harmonic equations of a [`Result`](@ref HarmonicSteadyState.Result), the
same derivatives that decide its stability. The computation is therefore the same whether
the equations come from the harmonic balance method, Krylov-Bogoliubov averaging or
QuantumCumulants.jl mean-field equations.

Three functions cover it:

- [`get_susceptibility`](@ref) gives the complex response ``\chi(\Omega)`` of a variable to a force on its own equations.
- [`get_noise_spectrum`](@ref) gives the power spectral density of a variable driven by white noise.
- [`plot_linear_response`](@ref) plots the noise spectrum over a one dimensional sweep.

## Conventions

A force ``\mathbf{f}`` is added to the right-hand side of the harmonic equations, linearised
around the steady state as
``J_2 \delta\ddot{\mathbf{u}} + J_1 \delta\dot{\mathbf{u}} + J_0 \delta\mathbf{u} = \mathbf{f}``.
For harmonic balance equations this is a force on the natural equation, projected onto each
harmonic. For mean-field equations ``\dot{a} = \dots + \xi`` it is the input ``\xi`` of
input-output theory. Time dependences go as ``e^{-i\Omega t}``. A pair of quadratures ``(u, v)`` of a harmonic
``\omega`` describes the complex amplitude ``z = u + i v`` of ``\mathrm{Re}[z\, e^{-i\omega t}]``.
For mean-field equations, ``\langle a \rangle = a_r + i a_i`` is such a pair with ``\omega = 0``.

The frame of the probe frequency is a type:

- [`LabFrame`](@ref) (default): a probe at ``\Omega`` is detuned by ``\Omega - \omega_k`` from each harmonic ``\omega_k`` of the variable, and their responses add up at ``\Omega``.
- [`HarmonicFrame`](@ref): ``\Omega`` is the detuning from the harmonic itself. This requires a variable with a single harmonic.

Mean-field equations have no harmonic ansatz, so both frames are the frame the equations
are written in. For harmonic balance results the two differ by the drive frequency, see the
[linear response tutorial of HarmonicBalance.jl](https://quantumengineeredsystems.github.io/HarmonicBalance.jl/stable/tutorials/linear_response).

## Noise spectrum of a Kerr cavity

Take a coherently driven Kerr cavity in the frame of the drive, with detuning ``\Delta``,
Kerr nonlinearity ``K``, drive ``F`` and loss rate ``\kappa``:

```@example linear_response
using HarmonicSteadyState, QuantumCumulants, Plots

h = FockSpace(:cavity)
@qnumbers a::Destroy(h)
@variables Δ::Real K::Real F::Real κ::Real

H = -Δ * a' * a + K / 2 * a'^2 * a^2 + F * (a + a')
eqs = complete(meanfield([a, a'], H, [a]; rates=[κ], order=1))
harmonic_eq = HarmonicEquation(eqs, [Δ, K, F, κ])

varied = Δ => range(-0.03, 0.1, 261)
fixed = (K => 0.001, F => 0.05, κ => 0.02)
result = get_steady_states(harmonic_eq, TotalDegree(), varied, fixed; show_progress=false)
plot(result; y="aᵣ^2 + aᵢ^2", class="stable")
```

The cavity is bistable. The noise spectrum of ``\langle a \rangle`` on each stable branch shows
the cavity mode, which softens to ``\Omega = 0`` where the branch ends at a saddle-node
bifurcation:

```@example linear_response
aᵣ = result.problem.variables[1]
Ω_range = range(-0.1, 0.1, 401)
plot(
    plot_linear_response(result, aᵣ, 1; Ω_range, transform=log10, title="branch 1"),
    plot_linear_response(result, aᵣ, 2; Ω_range, transform=log10, title="branch 2");
    size=(800, 350),
)
```

Points of the sweep where the branch is not stable stay blank. Both quadratures of a pair
select the same amplitude, so `aᵢ` gives the same spectrum as `aᵣ`.

## Susceptibility and transmission

[`get_susceptibility`](@ref) returns ``\chi(\Omega)`` as an array of size
`(length(Ω_range), size(result)...)`, with `NaN` where the steady state is not in the class.
A branch can also be given per point of the sweep, for instance to follow the high
amplitude branch up to its end and the low amplitude branch beyond:

```@example linear_response
branches = [stable ? 1 : 2 for stable in get_class(result, 1, "stable")]
χ = get_susceptibility(result, aᵣ, branches; Ω_range)
size(χ)
```

For a cavity coupled to a transmission line at rate ``\kappa_{\mathrm{ext}}``, input-output
theory gives the transmission ``S_{21} = 1 - \kappa_{\mathrm{ext}} \chi / 2``:

```@example linear_response
κ_ext = 0.01
S21 = 1 .- κ_ext / 2 .* χ
heatmap(
    result.swept_parameters[Δ], Ω_range, 20 .* log10.(abs.(S21));
    xlabel="Δ", ylabel="Ω", colorbar_title="S21 (dB)", c=:matter, clims=(-10, 5),
)
```

Close to the end of a branch, the soft mode amplifies the probe and the transmission exceeds
one.

The [forward transmission example](examples/forward_transmission.md) applies this to magnon
three-wave mixing.

## Scope

The response is as accurate as the harmonic equations. The slow flow drops the second
slow-time derivatives and so misplaces the response far from the harmonics of the ansatz.
Harmonic equations that keep them (`degree=3` in HarmonicBalance.jl) give the exact response
of a linear system at any probe frequency. For a variable with several harmonics, the noise
spectrum leaves out noise converted between different harmonics.

A problem built from explicitly entered equations does not retain the harmonic variables, so
its response is undefined. The linear response of a limit cycle is not implemented.

## API

```@docs; canonical=false
get_susceptibility
get_noise_spectrum
HarmonicSteadyState.LinearResponse.ResponseFrame
LabFrame
HarmonicFrame
plot_linear_response
```
