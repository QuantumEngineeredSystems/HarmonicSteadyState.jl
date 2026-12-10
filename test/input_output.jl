using HarmonicSteadyState, QuantumCumulants, Test
using Symbolics: Symbolics, Num
using QuestBase: RealPart, ImaginaryPart

@testset "magnon-polariton" begin
    # Hilbertspace
    hm = FockSpace(:magnon)
    hc = FockSpace(:polariton)
    h = hm ⊗ hc

    # Operators
    @qnumbers m::Destroy(h, 1) c::Destroy(h, 2)
    @variables Δ::Real Vk::Real Ωd::Real γm::Real γk::Real
    param = [Δ, Vk, Ωd, γm, γk]

    H_RWA_sym = (
        Δ * m' * m +
        Δ / 2 * c' * c +
        Vk * m * c' * c' +
        Vk * m' * c * c +
        (Ωd * m + Ωd * m')
    )
    ops = [m, m', c, c']
    eqs_RWA = complete(meanfield(ops, H_RWA_sym, [m, c]; rates=[γm, γk], order=1))

    harmonic_eq = HarmonicEquation(eqs_RWA, param)

    fixed = (Δ => 0, Vk => 0.0002, γm => 0.1, γk => 0.01)
    drive_range = range(0, 1, 100)
    varied = (Ωd => drive_range)
    result = get_steady_states(harmonic_eq, TotalDegree(), varied, fixed)

    Ω_range = range(-0.2, 0.2, 500)

    @testset "S21" begin
        χ = get_susceptibility(result, m, 3, HarmonicFrame(); Ω_range)
        stable = get_class(result, 3, "stable")
        @test all(isnan, χ[:, .!stable])
        χ = χ[:, stable]

        κ_ext = 0.05
        S21 = 1 .- χ * κ_ext / 2

        @test minimum(abs.(S21)) > 0
        @test maximum(abs.(S21)) < 1

        # S21(-Ω) = conj(S21(Ω))
        @test S21[1:250, :] ≈ conj(reverse(S21[251:end, :]; dims=1)) atol = 1e-12

        @testset "peaks" begin
            using Peaks
            absline = -1 .* abs.(S21[:, end])
            idxs, _ = findmaxima(absline)
            @test length(idxs) == 2
        end
    end
end

@testset "detuned cavity" begin
    # ⟨ȧ⟩ = -iΔ⟨a⟩ - κ⟨a⟩/2 - iF responds as χ(Ω) = 1 / (κ/2 - i(Ω - Δ)) for e^{-iΩt}
    h = FockSpace(:cavity)
    @qnumbers a::Destroy(h)
    @variables Δ::Real κ::Real F::Real
    eqs = complete(meanfield([a, a'], Δ * a' * a + F * (a + a'), [a]; rates=[κ], order=1))
    harmonic_eq = HarmonicEquation(eqs, [Δ, κ, F])
    result = get_steady_states(
        harmonic_eq, TotalDegree(), (F => [0.01]), (Δ => 0.3, κ => 0.1); show_progress=false
    )
    aᵣ, aᵢ = result.problem.variables
    @test only(result.solutions)[1] ≈
        [real(-0.01 / (0.3 - 0.05im)), imag(-0.01 / (0.3 - 0.05im))]

    Ω_range = range(-1, 1, 201)
    χ = vec(get_susceptibility(result, a, 1, HarmonicFrame(); Ω_range))
    @test χ ≈ @. 1 / (0.05 - im * (Ω_range - 0.3))
    # without its frame frequency, ⟨a⟩ has no lab frame, and a quadrature is no natural variable
    @test_throws ErrorException get_susceptibility(result, a, 1, LabFrame(); Ω_range)
    @test_throws ErrorException get_susceptibility(result, aᵣ, 1, HarmonicFrame(); Ω_range)

    # with it, the lab frame is the frame of the equations shifted by the drive frequency
    @variables ωd::Real
    # the frequency is given once, in terms of the parameters
    @test_throws ErrorException HarmonicEquation(eqs, [Δ, κ, F]; frequencies=Dict(a => ωd))
    @test_throws ErrorException HarmonicEquation(
        eqs, [Δ, κ, F, ωd]; frequencies=Dict(a => ωd, a' => -ωd)
    )
    harmonic_eq = HarmonicEquation(eqs, [Δ, κ, F, ωd]; frequencies=Dict(a => ωd))
    result = get_steady_states(
        harmonic_eq,
        TotalDegree(),
        (F => [0.01]),
        (Δ => 0.3, κ => 0.1, ωd => 5.0);
        show_progress=false,
    )
    @test vec(get_susceptibility(result, a, 1, LabFrame(); Ω_range=Ω_range .+ 5)) ≈ χ
    # a linear cavity converts no noise from the mirror frequency
    psd = vec(get_noise_spectrum(result, a, 1, LabFrame(); Ω_range=Ω_range .+ 5))
    @test psd ≈ abs2.(χ)
end

@testset "average without rotation" begin
    # ⟨a⁺b⟩ of two modes in the same frame does not rotate, yet stays complex
    h = FockSpace(:a) ⊗ FockSpace(:b)
    @qnumbers a::Destroy(h, 1) b::Destroy(h, 2)
    @variables Δ::Real g::Real κ::Real F::Real ωd::Real
    H = Δ * a' * a + Δ * b' * b + g * (a' * b + b' * a) + F * (a + a')
    eqs = complete(meanfield([a, b, a' * b], H, [a, b]; rates=[κ, κ], order=2))
    harmonic_eq = HarmonicEquation(
        eqs, [Δ, g, κ, F, ωd]; frequencies=Dict(a => ωd, b => ωd)
    )
    @test [hv.kind for hv in harmonic_eq.variables[5:6]] == [RealPart, ImaginaryPart]
    @test all(hv -> isequal(hv.ω, 0), harmonic_eq.variables[5:6])
    result = get_steady_states(
        harmonic_eq,
        TotalDegree(),
        (F => [0.01]),
        (Δ => 0.3, g => 0.1, κ => 0.1, ωd => 5.0);
        show_progress=false,
    )
    Ω_range = range(-1, 1, 11)
    @test get_susceptibility(result, a' * b, 1, LabFrame(); Ω_range) ≈
        get_susceptibility(result, a' * b, 1, HarmonicFrame(); Ω_range)
end

@testset "input on higher moments" begin
    # the input ξ on ċ also drives ⟨c⁺c⟩ and ⟨cc⟩; the drive F(c + c⁺) is the input ξ = -iF
    h = FockSpace(:cavity)
    @qnumbers c::Destroy(h)
    @variables K::Real κ::Real Δ::Real F::Real
    H = -Δ * c' * c + K * c'^2 * c^2 + F * (c + c')
    eqs = complete(meanfield([c, c' * c, c * c], H, [c]; rates=[κ], order=2))
    harmonic_eq = HarmonicEquation(eqs, [K, κ, Δ, F])
    drive = Symbolics.derivative.([eq.rhs for eq in harmonic_eq.equations], F)
    @test isequal(Symbolics.expand.(drive .+ harmonic_eq.forcing[:, 2]), zeros(Num, 5))
    # beyond the averages of modes, an average is forced on its own equation
    @test isequal(harmonic_eq.forcing[:, 3:5], Num[0 0 0; 0 0 0; 1 0 0; 0 1 0; 0 0 1])
end
