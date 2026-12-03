using HarmonicBalance, Test

@testset "get_steady_states API" begin
    using HarmonicSteadyState: OrderedDict

    @variables ξ, ω1, t, ω, F, γ, λ, x(t), y(t)
    eqs = [d(x, t, 2) + (ω1^2 - λ * cos(2 * ω * t)) * x + γ * d(x, t)]

    diff_eq = DifferentialEquation(eqs, [x])

    add_harmonic!(diff_eq, x, ω) # drive frequency, close to ω1

    harmonic_eq = get_harmonic_equations(diff_eq)

    varied = ω => range(0.7, 1.3, 10)
    @test_throws MethodError get_steady_states(harmonic_eq, varied)
    @test_throws ArgumentError get_steady_states(harmonic_eq, Dict(varied))

    fixed_double = Dict(ω1 => 1.0, γ => 0.005, λ => 0.1, ω => 1.0)
    @test_throws ArgumentError get_steady_states(harmonic_eq, Dict(varied), fixed_double)

    fixed_extra = Dict(ω1 => 1.0, γ => 0.005, λ => 0.1, ξ => 1.0)
    @test_throws ArgumentError get_steady_states(harmonic_eq, Dict(varied), fixed_extra)
    @test_throws "allow_unused_fixed" get_steady_states(
        harmonic_eq, Dict(varied), fixed_extra
    )

    # opt in: the unused fixed parameter ξ is dropped, the result equals the one without it
    r_extra = get_steady_states(
        harmonic_eq,
        TotalDegree(),
        Dict(varied),
        fixed_extra;
        allow_unused_fixed=true,
        show_progress=false,
    )
    r_clean = get_steady_states(
        harmonic_eq,
        TotalDegree(),
        Dict(varied),
        Dict(ω1 => 1.0, γ => 0.005, λ => 0.1);
        show_progress=false,
    )
    @test !any(isequal(ξ), keys(r_extra.fixed_parameters))
    @test r_extra.solutions == r_clean.solutions
    prob_extra = HarmonicSteadyState.HomotopyContinuationProblem(
        harmonic_eq, OrderedDict(varied), OrderedDict(fixed_extra); allow_unused_fixed=true
    )
    @test !any(isequal(ξ), keys(prob_extra.fixed_parameters))

    # unknown swept parameters still raise, with or without the keyword
    swept_extra = Dict(varied, ξ => range(0, 1, 3))
    fixed_ok = Dict(ω1 => 1.0, γ => 0.005, λ => 0.1)
    @test_throws ArgumentError get_steady_states(
        harmonic_eq, TotalDegree(), swept_extra, fixed_ok; allow_unused_fixed=true
    )

    fixed = Dict(ω1 => 1.0, γ => 0.005, λ => 0.1)
    prob = HarmonicSteadyState.HomotopyContinuationProblem(
        harmonic_eq, OrderedDict(varied), OrderedDict(fixed)
    )
    @test_throws MethodError get_steady_states(prob, Dict())
    @test_throws MethodError get_steady_states(prob, varied, fixed)
    r = get_steady_states(prob, HarmonicSteadyState.WarmUp(), show_progress=false)
    # ^ throws a warning that no solutions found

end
