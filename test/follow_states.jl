using HarmonicBalance
using HarmonicSteadyState
using HarmonicSteadyState: OrderedDict
using LinearAlgebra: norm
using Symbolics: @variables
using Test

@testset "follow_states, morse_index, and poincare_hopf_index (#185)" begin
    @variables t x1(t) x2(t) ω ω0 γ α F J
    de = DifferentialEquation(
        [
            d(d(x1, t), t) + γ * d(x1, t) + ω0^2 * x1 + α * x1^3 - J * x2 - F * cos(ω * t),
            d(d(x2, t), t) + γ * d(x2, t) + ω0^2 * x2 + α * x2^3 - J * x1 - F * cos(ω * t),
        ],
        [x1, x2],
    )
    add_harmonic!(de, x1, ω)
    add_harmonic!(de, x2, ω)
    heq = get_harmonic_equations(de)
    fixed = OrderedDict(ω0 => 1.0, γ => 0.01, α => 1.0, F => 0.01, ω => 1.1)
    Jend = 0.05

    r0 = get_steady_states(
        heq, TotalDegree(), OrderedDict(J => [0.0]), fixed; show_progress=false
    )
    r1 = get_steady_states(
        heq, TotalDegree(), OrderedDict(J => [Jend]), fixed; show_progress=false
    )

    @testset "morse_index and poincare_hopf_index on Result" begin
        mi0 = morse_index(r0)[1]
        phys0 = findall(r0.classes["physical"][1])
        @test length(phys0) == 9
        @test count(==(0), mi0[phys0]) == 4
        @test count(==(1), mi0[phys0]) == 4
        @test count(==(2), mi0[phys0]) == 1
        @test poincare_hopf_index(r0)[1] == 1
        @test poincare_hopf_index(r1)[1] == 1
    end

    @testset "follow_states from uncoupled limit (J = 0 -> 0.05)" begin
        # Accepts a single-point Result directly
        out = follow_states(heq, r0, J => range(0.0, Jend; length=41), fixed)
        @test length(out) == 9
        @test count(b -> b.fate == :continued, out) == 6
        @test count(b -> b.fate == :fold, out) == 2
        @test count(b -> b.fate == :index_change, out) == 1

        # All 3 bifurcation events (2 folds + 1 pitchfork index change) occur near J ≈ 0.0085
        for b in out
            if b.fate != :continued
                @test 0.007 < b.at < 0.010
                @test !isempty(b.events)
            end
        end

        # Default continues past :index_change, so 7 states survive at J = 0.05 and PH == 1
        @test out.poincare_hopf[1] == 1
        @test out.poincare_hopf[end] == 1
        @test count(out.result.classes["physical"][end]) == 7

        # Branch identity is preserved and embedded Result works with standard helpers
        @test length(out.result.solutions) == 41
        @test length(out.result.solutions[1]) == 9

        # stop_on_index_change=true matches reference script behavior
        out_stop = follow_states(
            heq,
            r0,
            J => range(0.0, Jend; length=41),
            fixed;
            stop_on_index_change=true,
            bisect_iters=0,
        )
        idx_branch = only(findall(b -> b.fate == :index_change, out_stop))
        @test length(out_stop[idx_branch].states) < 41
    end

    @testset "Start state input formats (StateDicts and raw vectors)" begin
        phys0 = findall(r0.classes["physical"][1])
        dicts = [r0[1][b] for b in phys0[1:2]]
        out_d = follow_states(heq, dicts, J => range(0.0, 0.01; length=5), fixed)
        @test length(out_d) == 2

        vecs = [real.(r0.solutions[1][b]) for b in phys0[1:2]]
        out_v = follow_states(heq, vecs, J => range(0.0, 0.01; length=5), fixed)
        @test length(out_v) == 2
        @test [b.fate for b in out_d] == [b.fate for b in out_v]

        # Invalid start state raises ArgumentError
        @test_throws ArgumentError follow_states(
            heq, [[10.0, 10.0, 10.0, 10.0]], J => range(0.0, 0.01; length=3), fixed
        )
    end
end
