using HarmonicBalance
using HarmonicSteadyState
using LinearAlgebra: norm
using Symbolics: @variables
using Test

@testset "certify_solutions! (Fourier l1 radii-polynomial verifier)" begin
    @variables t x(t) y(t) ω ω0 γ α F λp η J

    @testset "Hardening Duffing HB [ω, 3ω]" begin
        deq = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + ω0^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(deq, x, ω)
        add_harmonic!(deq, x, 3ω)
        eom = get_harmonic_equations(deq)
        res = get_steady_states(
            eom,
            Dict(ω => [1.3]),
            Dict(γ => 0.01, ω0 => 1.0, α => 1.0, F => 0.05);
            show_progress=false,
        )
        radii = certify_solutions!(res)
        phys_idx = findall(res.classes["physical"][1])
        @test length(phys_idx) == 3
        @test all(res.classes["verified"][1][phys_idx])
        @test all(r -> 0 < r < 1e-2, radii[1][phys_idx])
        # Non-physical roots are not verified and have NaN radius
        for b in eachindex(res.solutions[1])
            if !res.classes["physical"][1][b]
                @test !res.classes["verified"][1][b]
                @test isnan(radii[1][b])
            end
        end
    end

    @testset "Pure Duffing (#112): spurious M=2 uncertified, true M=3 certified" begin
        deq2 = DifferentialEquation(d(x, t, 2) + 0.05 * d(x, t) + x^3 ~ cos(ω * t), x)
        add_harmonic!(deq2, x, ω)
        add_harmonic!(deq2, x, 3ω)
        eom2 = get_harmonic_equations(deq2)
        res2 = get_steady_states(
            eom2, TotalDegree(), Dict(ω => [0.369]), Dict(); show_progress=false
        )
        radii2 = certify_solutions!(res2)
        @test sum(res2.classes["verified"][1]) == 0
        for b in findall(res2.classes["physical"][1])
            @test isinf(radii2[1][b])
        end

        deq3 = deepcopy(deq2)
        add_harmonic!(deq3, x, 5ω)
        eom3 = get_harmonic_equations(deq3)
        res3 = get_steady_states(
            eom3, TotalDegree(), Dict(ω => [1.36]), Dict(); show_progress=false
        )
        radii3 = certify_solutions!(res3)
        p3 = findall(res3.classes["physical"][1])
        @test length(p3) == 3
        @test all(res3.classes["verified"][1][p3])
        @test all(r -> 0 < r < 1e-2, radii3[1][p3])
    end

    @testset "Parametric oscillator (Mathieu-Duffing)" begin
        deq = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + (ω0^2 - λp * cos(2 * ω * t)) * x + α * x^3 ~ 0, x
        )
        add_harmonic!(deq, x, ω)
        add_harmonic!(deq, x, 3ω)
        eom = get_harmonic_equations(deq)
        res = get_steady_states(
            eom,
            Dict(ω => [1.0]),
            Dict(γ => 0.01, ω0 => 1.0, α => 1.0, λp => 0.1);
            show_progress=false,
        )
        radii = certify_solutions!(res)
        p = findall(res.classes["physical"][1])
        @test length(p) == 3
        @test all(res.classes["verified"][1][p])
        @test all(r -> 0 <= r < 1e-5, radii[1][p])
    end

    @testset "Coupled 2-DOF Duffing oscillator" begin
        deq = DifferentialEquation(
            [
                d(x, t, 2) + γ * d(x, t) + ω0^2 * x + α * x^3 + J * y ~ F * cos(ω * t),
                d(y, t, 2) + γ * d(y, t) + ω0^2 * y + α * y^3 + J * x ~ 0,
            ],
            [x, y],
        )
        add_harmonic!(deq, x, ω)
        add_harmonic!(deq, y, ω)
        eom = get_harmonic_equations(deq)
        res = get_steady_states(
            eom,
            TotalDegree(),
            Dict(ω => [1.3]),
            Dict(γ => 0.05, ω0 => 1.0, α => 0.5, F => 0.05, J => 0.1);
            show_progress=false,
        )
        radii = certify_solutions!(res)
        p = findall(res.classes["physical"][1])
        @test !isempty(p)
        @test all(res.classes["verified"][1][p])
        @test all(r -> 0 < r < 1e-2, radii[1][p])
    end

    @testset "Nonlinear damping (velocity nonlinearity)" begin
        deq = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + ω0^2 * x + α * x^3 + η * x^2 * d(x, t) ~
                F * cos(ω * t),
            x,
        )
        add_harmonic!(deq, x, ω)
        add_harmonic!(deq, x, 3ω)
        eom = get_harmonic_equations(deq)
        res = get_steady_states(
            eom,
            Dict(ω => [1.1]),
            Dict(γ => 0.05, ω0 => 1.0, α => 0.5, η => 0.1, F => 0.05);
            show_progress=false,
        )
        radii = certify_solutions!(res)
        p = findall(res.classes["physical"][1])
        @test !isempty(p)
        @test all(res.classes["verified"][1][p])
        @test all(r -> 0 < r < 1e-4, radii[1][p])
    end
end
