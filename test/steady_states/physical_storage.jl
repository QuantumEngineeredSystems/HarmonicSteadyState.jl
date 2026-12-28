using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState:
    OrderedDict,
    CompletenessLevel,
    PhysicalPointSolutions,
    certificate,
    branch_count,
    get_branch
using Test

@testset "PhysicalOnly Storage, Accessors, Stitching, and Certificate" begin
    @variables α ω ω0 F γ t x(t)
    diff_eq = DifferentialEquation(
        d(x, t, 2) + γ * d(x, t) + ω0^2 * x + α * x^3 ~ F * cos(ω * t), x
    )
    add_harmonic!(diff_eq, x, ω)
    heq = get_harmonic_equations(diff_eq)
    fixed = OrderedDict(α => 1.0, ω0 => 1.0, γ => 0.02, F => 0.05)
    varied = OrderedDict(ω => collect(range(0.9, 1.3, 12)))

    res_all = get_steady_states(
        heq,
        WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions()),
        varied,
        fixed,
    )
    res_phys = get_steady_states(
        heq, WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()), varied, fixed
    )

    @test res_phys.solutions isa Vector{PhysicalPointSolutions}
    @test is_complete(res_phys)
    @test certificate(res_phys).level == CompletenessLevel.PROVEN_HOMOTOPY

    # Exact physical & stable counts match AllSolutions across the entire sweep (including folds)
    @test phase_diagram(res_phys; class="physical") ==
        phase_diagram(res_all; class="physical")
    @test phase_diagram(res_phys; class="stable") == phase_diagram(res_all; class="stable")

    # Verify branch-indexed accessors stay consistent across fold births and deaths
    nb = branch_count(res_phys)
    @test nb >= 3
    for b in 1:nb
        br = get_branch(res_phys, b)
        cl = get_class(res_phys, b, "physical")
        @test length(br) == length(varied[ω])
        @test length(cl) == length(varied[ω])
        for i in eachindex(br)
            if cl[i]
                @test all(isfinite, br[i])
                s_dict = get_single_solution(res_phys; branch=b, index=i)
                @test all(isfinite, values(s_dict))
            else
                @test all(isnan, br[i])
            end
        end
    end

    # Attractors match
    att_phys = attractors(res_phys; class="stable")
    att_all = attractors(res_all; class="stable")
    for i in eachindex(att_phys)
        @test length(att_phys[i]) == length(att_all[i])
    end

    # transform_solutions & get_branches
    amp = get_branches(res_phys, "sqrt(u1^2 + v1^2)"; class="physical")
    @test length(amp) == nb
    @test any(v -> any(isfinite, v), amp)

    # AllSolutions max_bytes guard
    @test_throws ArgumentError get_steady_states(
        heq,
        WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions(; max_bytes=16)),
        varied,
        fixed,
    )
end
