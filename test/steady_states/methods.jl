using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState: OrderedDict
using Random: Random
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

@testset "Polyhedral complex coordinates" begin
    @variables t x1(t) x2(t) ω ω1 ω2 γ α F J
    eq1 = d(d(x1, t), t) + γ * d(x1, t) + ω1^2 * x1 + α * x1^3 - J * x2 ~ F * cos(ω * t)
    eq2 = d(d(x2, t), t) + γ * d(x2, t) + ω2^2 * x2 + α * x2^3 - J * x1 ~ 0
    de = DifferentialEquation([eq1, eq2], [x1, x2])
    add_harmonic!(de, x1, ω)
    add_harmonic!(de, x2, ω)
    heq = get_harmonic_equations(de)

    fixed = OrderedDict(ω1 => 1.0, ω2 => 1.05, γ => 0.2, α => 1.0, F => 0.3, J => 0.2)
    varied = OrderedDict(ω => range(0.95, 1.05, 5))

    res_zw = get_steady_states(
        heq,
        WarmUp(; warm_up_method=Polyhedral(; complex_coordinates=true), seed=UInt32(1)),
        varied,
        fixed;
        show_progress=false,
    )
    res_uv = get_steady_states(
        heq,
        WarmUp(; warm_up_method=Polyhedral(; complex_coordinates=false), seed=UInt32(1)),
        varied,
        fixed;
        show_progress=false,
    )
    @test length(res_zw.solutions[1]) == 9
    @test length(res_uv.solutions[1]) == 9
    @test sum(reduce(vcat, get_class(res_zw, "stable"))) ==
        sum(reduce(vcat, get_class(res_uv, "stable")))
end

@testset "Monodromy" begin
    @variables α ω ω0 λ γ t x(t)
    de = DifferentialEquation(
        d(d(x, t), t) + γ * d(x, t) + ω0^2 * (1 - λ * cos(2 * ω * t)) * x + α * x^3, x
    )
    add_harmonic!(de, x, ω)
    heq = get_harmonic_equations(de)

    fixed = OrderedDict(α => 1.0, ω0 => 1.0, λ => 0.2, γ => 0.01)
    varied = OrderedDict(ω => range(0.95, 1.05, 5))

    res_mono = get_steady_states(
        heq, Monodromy(; target_solutions_count=5), varied, fixed; show_progress=false
    )
    @test length(res_mono.solutions[1]) == 5

    res_sym = get_steady_states(
        heq,
        WarmUp(;
            warm_up_method=Monodromy(; group_actions=x -> -x, max_loops_no_progress=10)
        ),
        varied,
        fixed;
        show_progress=false,
    )
    @test length(res_sym.solutions[1]) == 5
    @test sum(reduce(vcat, get_class(res_sym, "stable"))) ==
        sum(reduce(vcat, get_class(res_mono, "stable")))
end

@testset "DecoupledHomotopy" begin
    @variables t x1(t) x2(t) x3(t) ω ω0 γ α λ F J dummy
    @test_throws ArgumentError DecoupledHomotopy(HarmonicSteadyState.Num[])

    @testset "2-Duffing with undriven oscillator" begin
        eq1 = d(d(x1, t), t) + γ * d(x1, t) + ω0^2 * x1 + α * x1^3 - J * x2 ~ F * cos(ω * t)
        eq2 = d(d(x2, t), t) + γ * d(x2, t) + ω0^2 * x2 + α * x2^3 - J * x1 ~ 0
        de = DifferentialEquation([eq1, eq2], [x1, x2])
        add_harmonic!(de, x1, ω)
        add_harmonic!(de, x2, ω)
        heq = get_harmonic_equations(de)

        fixed = OrderedDict(ω0 => 1.0, γ => 0.2, α => 1.0, F => 0.3, J => 0.2)
        varied = OrderedDict(ω => range(0.95, 1.05, 3))

        res_dh = get_steady_states(
            heq, DecoupledHomotopy(J; seed=UInt32(1)), varied, fixed; show_progress=false
        )
        res_ph = get_steady_states(
            heq,
            WarmUp(; warm_up_method=Polyhedral(), seed=UInt32(1)),
            varied,
            fixed;
            show_progress=false,
        )
        @test length(res_dh.solutions[1]) == 9
        @test sum(reduce(vcat, get_class(res_dh, "stable"))) ==
            sum(reduce(vcat, get_class(res_ph, "stable")))

        @test_throws ArgumentError get_steady_states(
            heq, DecoupledHomotopy(dummy), varied, fixed; show_progress=false
        )
    end

    @testset "3-KPO symmetry quotient and streaming" begin
        eq1 =
            d(d(x1, t), t) +
            γ * d(x1, t) +
            ω0^2 * (1 - λ * cos(2 * ω * t)) * x1 +
            α * x1^3 - J * x2 ~ 0
        eq2 =
            d(d(x2, t), t) +
            γ * d(x2, t) +
            ω0^2 * (1 - λ * cos(2 * ω * t)) * x2 +
            α * x2^3 - J * (x1 + x3) ~ 0
        eq3 =
            d(d(x3, t), t) +
            γ * d(x3, t) +
            ω0^2 * (1 - λ * cos(2 * ω * t)) * x3 +
            α * x3^3 - J * x2 ~ 0
        de = DifferentialEquation([eq1, eq2, eq3], [x1, x2, x3])
        for xi in (x1, x2, x3)
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)

        fixed = OrderedDict(ω0 => 1.0, γ => 0.2, α => 1.0, λ => 0.3, J => 0.2)
        varied = OrderedDict(ω => range(0.98, 1.02, 2))

        res_stream = get_steady_states(
            heq, DecoupledHomotopy(J; streaming=true), varied, fixed; show_progress=false
        )
        res_nostream = get_steady_states(
            heq, DecoupledHomotopy(J; streaming=false), varied, fixed; show_progress=false
        )
        res_z2 = get_steady_states(
            heq,
            WarmUp(;
                warm_up_method=DecoupledHomotopy(J; group_actions=x -> -x, streaming=true)
            ),
            varied,
            fixed;
            show_progress=false,
        )
        @test length(res_stream.solutions[1]) == 125
        @test length(res_nostream.solutions[1]) == 125
        @test length(res_z2.solutions[1]) == 125
        @test sum(reduce(vcat, get_class(res_z2, "stable"))) ==
            sum(reduce(vcat, get_class(res_stream, "stable")))
    end
end
