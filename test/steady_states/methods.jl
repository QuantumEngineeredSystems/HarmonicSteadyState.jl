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

@testset "Monodromy (#25)" begin
    m = Monodromy()
    @test m isa HarmonicSteadyState.HomotopyContinuationMethod
    @test WarmUp(; warm_up_method=m) isa WarmUp

    @testset "Coupled Duffing auto-seeded Monodromy" begin
        @variables t ω γ α F J x1(t) x2(t)
        deq = DifferentialEquation(
            [
                d(x1, t, 2) + γ * d(x1, t) + 1.0 * x1 + α * x1^3 + J * x2 ~ F * cos(ω * t),
                d(x2, t, 2) + γ * d(x2, t) + 1.05 * x2 + α * x2^3 + J * x1 ~ F * cos(ω * t),
            ],
            [x1, x2],
        )
        add_harmonic!(deq, x1, ω)
        add_harmonic!(deq, x2, ω)
        eom = get_harmonic_equations(deq)
        fixed = OrderedDict(γ => 0.01, α => 1.0, F => 0.05, J => 0.05)
        varied = OrderedDict(ω => range(1.05, 1.15, 3))

        res_td = get_steady_states(eom, TotalDegree(), varied, fixed; show_progress=false)
        res_mono = get_steady_states(
            eom, Monodromy(; target_solutions_count=11), varied, fixed; show_progress=false
        )
        res_wu = get_steady_states(
            eom,
            WarmUp(; warm_up_method=Monodromy(; target_solutions_count=11)),
            varied,
            fixed;
            show_progress=false,
        )
        for i in eachindex(res_td.solutions)
            @test count(res_mono.classes["physical"][i]) ==
                count(res_td.classes["physical"][i])
            @test count(res_wu.classes["physical"][i]) ==
                count(res_td.classes["physical"][i])
            @test count(res_mono.classes["stable"][i]) == count(res_td.classes["stable"][i])
        end
    end

    @testset "Parametric oscillator with Z2 group_action" begin
        @variables t ω ω0 γ α λ x(t)
        deq = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + ω0^2 * (1 - λ * cos(2 * ω * t)) * x + α * x^3 ~ 0, x
        )
        add_harmonic!(deq, x, ω)
        eom = get_harmonic_equations(deq)
        fixed = OrderedDict(ω0 => 1.0, γ => 0.01, α => 1.0, λ => 0.1)
        varied = OrderedDict(ω => [1.0])

        res_td = get_steady_states(eom, TotalDegree(), varied, fixed; show_progress=false)
        res_mono = get_steady_states(
            eom,
            Monodromy(; group_action=x -> -x, equivalence_classes=true),
            varied,
            fixed;
            show_progress=false,
        )
        @test count(res_mono.classes["physical"][1]) == count(res_td.classes["physical"][1])
        @test count(res_mono.classes["stable"][1]) == count(res_td.classes["stable"][1])
    end
end
