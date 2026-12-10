using HarmonicBalance
using HarmonicSteadyState
using HarmonicSteadyState: to_lab_frame
using LinearAlgebra: eigvals
using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, solve
using Test

@variables t ω0 κ F ω K g Ωm γ μ ω_lc
@variables a(t)::Complex x(t)

@testset "Kerr resonator" begin
    kerr =
        d(a, t) ~ -im * ω0 * a - κ / 2 * a - im * K * conj(a) * a * a - im * F * cos(ω * t)
    diff_eq = DifferentialEquation(kerr, a)
    add_harmonic!(diff_eq, a, ω)
    fixed = (ω0 => 1.0, κ => 0.1, K => 0.05, F => 0.1)
    f(z, p, τ) = -im * z - 0.05z - im * 0.05 * abs2(z) * z - im * 0.1 * cos(1.05τ)
    period = 2π / 1.05
    times = range(0, period, 50)
    # the counter-rotating half of the drive enters Krylov-Bogoliubov at second order
    @testset "$label" for (label, eom, tolerance) in (
        ("harmonic balance", get_harmonic_equations(diff_eq), 0.05),
        ("Krylov-Bogoliubov", get_krylov_equations(diff_eq; order=2), 5e-3),
    )
        result = get_steady_states(eom, ω => [1.05], fixed; show_progress=false)
        branch = argmin(b -> abs(result.solutions[1][b][1]), eachindex(result.solutions[1]))
        trace = to_lab_frame(result, a, times; index=1, branch)
        @test eltype(trace) == ComplexF64
        sol = solve(
            ODEProblem(f, trace[1], (0.0, 120period)), Tsit5(); abstol=1e-10, reltol=1e-10
        )
        @test maximum(abs, [sol(τ + 119period) for τ in times] .- trace) < tolerance
        velocity = to_lab_frame(result, d(a, t), times; index=1, branch)
        @test maximum(abs, velocity .- f.(trace, nothing, times)) < 2tolerance
    end

    @testset "linear susceptibility" begin
        linear = (ω0 => 1.0, κ => 0.1, K => 0.0, F => 0.1)
        Ω_range = [0.9, 1.0, 1.1]
        exact = 1 ./ (0.05 .- im .* (Ω_range .- 1.0))
        for eom in (get_harmonic_equations(diff_eq), get_krylov_equations(diff_eq; order=1))
            result = get_steady_states(eom, ω => [1.05], linear; show_progress=false)
            χ = get_susceptibility(result, a, 1, LabFrame(); Ω_range)
            @test vec(χ) ≈ exact
        end
    end
end

@testset "optomechanical stability" begin
    optomechanics = [
        d(a, t) ~ -im * (ω0 - g * x) * a - κ / 2 * a - im * F * exp(-im * ω * t),
        d(x, t, 2) + γ * d(x, t) + Ωm^2 * x ~ g * conj(a) * a,
    ]
    diff_eq = DifferentialEquation(optomechanics, [a, x])
    add_harmonic!(diff_eq, a, ω)
    # the second slow-time derivative of the mechanics carries its own oscillation
    eom = get_harmonic_equations(diff_eq; degree=3)
    ωs = range(0.9, 1.5, 13)
    result = get_steady_states(
        eom,
        ω => ωs,
        (ω0 => 1.0, κ => 0.1, F => 0.3, g => 0.1, Ωm => 0.3, γ => 0.01);
        show_progress=false,
    )
    # in the frame of the drive the equations are autonomous, with an exact Jacobian
    function stable(s, ωd)
        zr, zi, X = real.(s)
        Δ = ωd - 1.0 + 0.1X
        J = [
            -0.05 -Δ -0.1zi 0
            Δ -0.05 0.1zr 0
            0 0 0 1
            0.2zr 0.2zi -0.09 -0.01
        ]
        return maximum(real, eigvals(J)) < 0
    end
    for (i, ωd) in enumerate(ωs), (b, s) in enumerate(result.solutions[i])
        result.classes["physical"][i][b] || continue
        @test result.classes["stable"][i][b] == stable(s, ωd)
    end
end

@testset "complex van der Pol limit cycle" begin
    diff_eq = DifferentialEquation(d(a, t) ~ (μ - conj(a) * a) * a - im * ω0 * a, a)
    add_harmonic!(diff_eq, a, ω_lc)
    eom = get_harmonic_equations(diff_eq)
    result = get_limit_cycles(eom, μ => [0.5, 1.0], (ω0 => 1.3,), ω_lc; show_progress=false)
    for (μ_value, solutions) in zip([0.5, 1.0], result.solutions), s in solutions
        @test real(s[1]) ≈ 1.3
        @test abs(s[2]) ≈ sqrt(μ_value)
    end
end
