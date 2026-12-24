using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState: OrderedDict
using Random: Random
using Symbolics: Num
using Test

@testset "WarmUp" begin
    method = WarmUp()
    @test typeof(method).parameters[1] == ComplexF64

    method = WarmUp(; warm_up_method=TotalDegree())
    @test typeof(method).parameters[1] == ComplexF64

    method = WarmUp{ComplexF32}()
    @test typeof(method).parameters[1] == ComplexF32

    gamma = ComplexF32(cis(2π * rand(Random.Xoshiro(0x8f88209c), ComplexF32)))
    warmup_method = TotalDegree(; gamma=gamma)
    method = WarmUp(;
        warm_up_method=warmup_method, start_parameters=ComplexF32[0.0, 0.0, 0.0]
    )
    @test typeof(method).parameters[1] == ComplexF32

    method = WarmUp(;
        warm_up_method=TotalDegree(), start_parameters=ComplexF32[0.0, 0.0, 0.0]
    )
    @test typeof(method).parameters[1] == ComplexF64

    @testset "compute solutions" begin
        @variables α ω ω0 λ γ t x(t)
        diff_eq = DifferentialEquation(
            d(d(x, t), t) + γ * d(x, t) + ω0^2 * (1 - λ * cos(2 * ω * t)) * x + α * x^3, x
        )

        add_harmonic!(diff_eq, x, ω) #
        harmonic_eq = get_harmonic_equations(diff_eq)

        fixed = OrderedDict((α => 1.0, ω0 => 1.1, λ => 0.01, γ => 0.01))
        varied = OrderedDict((ω => range(0.9, 1.1, 20),))
        prob = HarmonicSteadyState.HomotopyContinuationProblem(harmonic_eq, varied, fixed)

        unique_fixed, input_array = HarmonicSteadyState._prepare_input_params(
            prob, varied, fixed
        )
        @test length.(input_array) == fill(5, 20)
    end
end

@testset "Polyhedral" begin
    method = Polyhedral()
    @test typeof(method).parameters[1] == ComplexF64

    method = Polyhedral{ComplexF32}(;)
    @test typeof(method).parameters[1] == ComplexF32

    @testset "compute solutions" begin
        @variables α ω ω0 λ γ t x(t)
        diff_eq = DifferentialEquation(
            d(d(x, t), t) + γ * d(x, t) + ω0^2 * (1 - λ * cos(2 * ω * t)) * x + α * x^3, x
        )

        add_harmonic!(diff_eq, x, ω) #
        harmonic_eq = get_harmonic_equations(diff_eq)

        fixed = OrderedDict((α => 1.0, ω0 => 1.1, λ => 0.001, γ => 0.01))
        varied = OrderedDict((ω => range(0.9, 1.1, 10),))
        result = get_steady_states(
            harmonic_eq,
            Polyhedral(; only_non_zero=true),
            varied,
            fixed;
            show_progress=false,
        )
        @test sum(reduce(vcat, get_class(result, "stable"))) == 0
    end
end

@testset "TotalDegree" begin
    gamma = ComplexF32(cis(2π * rand(Random.Xoshiro(0x8f88209c), ComplexF32)))
    method = TotalDegree(; gamma=gamma)
    @test typeof(method).parameters[1] == ComplexF32

    method = TotalDegree{ComplexF32}()
    @test typeof(method).parameters[1] == ComplexF32
end

@testset "DecoupledHomotopy" begin
    @variables t, x(t), y(t), z(t), ω0, ω, F, γ, α, λ, J, J12, J23, unknown_p

    @test_throws ArgumentError DecoupledHomotopy(Num[])
    m = DecoupledHomotopy(J)
    @test typeof(m).parameters[1] == ComplexF64
    @test occursin("DecoupledHomotopy", sprint(show, m))

    real_sols(res) = map(res.solutions) do sols
        rs = [real.(s) for s in sols if all(isfinite, s) && all(v -> abs(imag(v)) < 1e-8, s)]
        return sort(rs; by=v -> Tuple(round.(v; digits=6)))
    end

    @testset "2 coupled Duffings" begin
        eqs2 = [
            d(x, t, 2) + γ * d(x, t) + ω0^2 * x + α * x^3 - J * y ~ F * cos(ω * t),
            d(y, t, 2) + γ * d(y, t) + ω0^2 * y + α * y^3 - J * x ~ F * cos(ω * t),
        ]
        de2 = DifferentialEquation(eqs2, [x, y])
        add_harmonic!(de2, x, ω)
        add_harmonic!(de2, y, ω)
        eom2 = get_harmonic_equations(de2)

        fixed2 = (ω0 => 1.0, γ => 0.01, α => 1.0, F => 0.05, J => 0.05)
        swept2 = (ω => range(0.95, 1.15, 4),)

        res_td = get_steady_states(eom2, TotalDegree(), swept2, fixed2; show_progress=false)
        res_dh = get_steady_states(
            eom2, DecoupledHomotopy(J), swept2, fixed2; show_progress=false
        )
        res_wu = get_steady_states(
            eom2,
            WarmUp(; warm_up_method=DecoupledHomotopy(J)),
            swept2,
            fixed2;
            show_progress=false,
        )

        r_td, r_dh, r_wu = real_sols(res_td), real_sols(res_dh), real_sols(res_wu)
        @test all(r_td[i] ≈ r_dh[i] for i in eachindex(r_td))
        @test all(r_td[i] ≈ r_wu[i] for i in eachindex(r_td))

        @test_throws ArgumentError get_steady_states(
            eom2, DecoupledHomotopy(unknown_p), swept2, fixed2; show_progress=false
        )
    end

    @testset "3 coupled KPOs" begin
        eqs3 = [
            d(x, t, 2) + γ * d(x, t) + (ω0^2 - λ * cos(2 * ω * t)) * x + α * x^3 - J12 * y ~
            0,
            d(y, t, 2) + γ * d(y, t) + (ω0^2 - λ * cos(2 * ω * t)) * y + α * y^3 - J12 * x -
            J23 * z ~ 0,
            d(z, t, 2) + γ * d(z, t) + (ω0^2 - λ * cos(2 * ω * t)) * z + α * z^3 - J23 * y ~
            0,
        ]
        de3 = DifferentialEquation(eqs3, [x, y, z])
        for v in (x, y, z)
            add_harmonic!(de3, v, ω)
        end
        eom3 = get_harmonic_equations(de3)
        fixed3 = (ω0 => 1.0, γ => 0.01, α => 1.0, λ => 0.15, J12 => 0.03, J23 => 0.04)
        swept3 = (ω => [1.0, 1.05],)

        res_td = get_steady_states(
            eom3,
            WarmUp(; warm_up_method=TotalDegree()),
            swept3,
            fixed3;
            show_progress=false,
        )
        res_dh = get_steady_states(
            eom3, DecoupledHomotopy([J12, J23]), swept3, fixed3; show_progress=false
        )
        @test [count(s -> all(isfinite, s), sols) for sols in res_dh.solutions] == [125, 125]
        r_td, r_dh = real_sols(res_td), real_sols(res_dh)
        @test all(r_td[i] ≈ r_dh[i] for i in eachindex(r_td))
    end
end
