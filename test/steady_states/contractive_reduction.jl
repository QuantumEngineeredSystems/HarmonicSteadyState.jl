using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState: OrderedDict, CompletenessLevel, certificate, declare_variable
using Random: MersenneTwister
using Test

function _same_real_set_cap(
    A::Vector{Vector{Float64}}, B::Vector{Vector{Float64}}; tol::Float64=1e-5
)::Bool
    length(A) == length(B) || return false
    used = falses(length(B))
    for a in A
        found = false
        for (j, b) in enumerate(B)
            used[j] && continue
            if maximum(abs, a .- b; init=0.0) <= tol * max(1.0, maximum(abs, a; init=0.0))
                used[j] = true
                found = true
                break
            end
        end
        found || return false
    end
    return true
end

function _extract_real_all_cap(res, idx::Int; im_tol::Float64=1e-5)::Vector{Vector{Float64}}
    out = Vector{Float64}[]
    for s in res.solutions[idx]
        if all(c -> isfinite(c) && abs(imag(c)) < im_tol, s)
            push!(out, Float64[real(c) for c in s])
        end
    end
    return HarmonicSteadyState._dedup_real_solutions!(out; tol=1e-5)
end

function _extract_real_phys_cap(res, idx::Int)::Vector{Vector{Float64}}
    ps = res.solutions[idx]
    return [Vector{Float64}(ps[s]) for s in 1:length(ps)]
end

@testset "ContractiveReduction Certified Real Solver" begin
    @testset "N=40 Disordered Monostable Chain (m=0, R=1, CERTIFIED_CAP)" begin
        N = 40
        rng = MersenneTwister(101)
        @variables t ω γ J F
        xs = [declare_variable("xm_$i", t) for i in 1:N]
        ω0s = [1.25 + 0.3 * rand(rng) for _ in 1:N]
        αs = [0.8 + 0.4 * rand(rng) for _ in 1:N]
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + ω0s[i]^2 * xs[i] + αs[i] * xs[i]^3 -
            J * ((i > 1 ? xs[i - 1] : 0) + (i < N ? xs[i + 1] : 0)) ~ F * cos(ω * t) for
            i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.1, J => 0.05, F => 0.1)
        varied = OrderedDict(ω => [1.0, 1.05])

        res = get_steady_states(
            heq, ContractiveReduction(; max_active=0, show_progress=false), varied, fixed
        )
        @test is_complete(res)
        @test certificate(res).level == CompletenessLevel.CERTIFIED_CAP
        @test certificate(res).method == "contractive_global_m0"
        @test certificate(res).margin > 0.0
        @test phase_diagram(res; class="physical") == [1, 1]
    end

    @testset "N=4 Disordered Bistable Chain (m=2): Cross-Validation vs Polyhedral" begin
        N = 4
        @variables t ω γ α J F
        xs = [declare_variable("xb_$i", t) for i in 1:N]
        ω0s = [0.92, 1.35, 0.90, 1.40]
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + ω0s[i]^2 * xs[i] + α * xs[i]^3 -
            J * ((i > 1 ? xs[i - 1] : 0) + (i < N ? xs[i + 1] : 0)) ~ F * cos(ω * t) for
            i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, J => 0.03, F => 0.035)
        varied = OrderedDict(ω => [1.05])

        r_cap = get_steady_states(
            heq,
            ContractiveReduction(; max_active=4, show_progress=false),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        r_hc = get_steady_states(
            heq,
            WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_cap)
        @test certificate(r_cap).level == CompletenessLevel.CERTIFIED_CAP
        @test length(r_cap.solutions[1]) == 9
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_cap, 1), _extract_real_all_cap(r_hc, 1)
        )
    end

    @testset "N=20 Disordered Non-Reciprocal Chain (m=2, 40 Real Vars, CERTIFIED_CAP)" begin
        N = 20
        rng = MersenneTwister(202)
        @variables t ω γ α F
        xs = [declare_variable("xnr_$i", t) for i in 1:N]
        ω0s = [i in (6, 14) ? 0.91 : (1.30 + 0.25 * rand(rng)) for i in 1:N]
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + ω0s[i]^2 * xs[i] + α * xs[i]^3 -
            (i > 1 ? 0.08 * xs[i - 1] : 0) - (i < N ? 0.008 * xs[i + 1] : 0) ~
            F * cos(ω * t) for i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, F => 0.035)
        varied = OrderedDict(ω => [1.05])

        r_nr = get_steady_states(
            heq,
            ContractiveReduction(; max_active=4, show_progress=false),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_nr)
        @test certificate(r_nr).level == CompletenessLevel.CERTIFIED_CAP
        @test certificate(r_nr).method == "contractive_schur_m2"
        @test length(r_nr.solutions[1]) == 9
    end

    @testset "4x4 2D Lattice (N=16, 32 Real Vars, m=2, CERTIFIED_CAP)" begin
        L = 4
        N = L * L
        @variables t ω γ α J F
        xs = [declare_variable("xl_$i", t) for i in 1:N]
        idx2d(r, c) = (r - 1) * L + c
        eqs = []
        for r in 1:L, c in 1:L
            i = idx2d(r, c)
            w0 = i in (6, 11) ? 0.91 : 1.35
            coup = 0
            r > 1 && (coup += xs[idx2d(r - 1, c)])
            r < L && (coup += xs[idx2d(r + 1, c)])
            c > 1 && (coup += xs[idx2d(r, c - 1)])
            c < L && (coup += xs[idx2d(r, c + 1)])
            push!(
                eqs,
                d(xs[i], t, 2) + γ * d(xs[i], t) + w0^2 * xs[i] + α * xs[i]^3 - J * coup ~
                F * cos(ω * t),
            )
        end
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, J => 0.025, F => 0.035)
        varied = OrderedDict(ω => [1.05])

        r_2d = get_steady_states(
            heq,
            ContractiveReduction(; max_active=4, show_progress=false),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_2d)
        @test certificate(r_2d).level == CompletenessLevel.CERTIFIED_CAP
        @test length(r_2d.solutions[1]) == 9
    end

    @testset "Van der Pol Nonlinear Damping (Global Uniqueness at Negative Detuning)" begin
        @variables t ω γ η α F x(t)
        de = DifferentialEquation(
            d(x, t, 2) + (γ + η * x^2) * d(x, t) + 0.8^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(de, x, ω)
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.1, η => 2.0, α => 1.0, F => 0.5)
        varied = OrderedDict(ω => [1.2])

        r_vdp = get_steady_states(
            heq, ContractiveReduction(; max_active=0, show_progress=false), varied, fixed
        )
        r_hc = get_steady_states(
            heq, WarmUp(Polyhedral(); show_progress=false), varied, fixed
        )
        @test is_complete(r_vdp)
        @test certificate(r_vdp).method == "contractive_global_m0"
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_vdp, 1), _extract_real_all_cap(r_hc, 1)
        )
    end

    @testset "Competing Cubic-Quintic & H=[0,1] DC+1w" begin
        @variables t ω γ α3 α5 F x(t)
        de_cq = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.8^2 * x + α3 * x^3 + α5 * x^5 ~ F * cos(ω * t), x
        )
        add_harmonic!(de_cq, x, ω)
        heq_cq = get_harmonic_equations(de_cq)
        r_cq = get_steady_states(
            heq_cq,
            ContractiveReduction(; max_active=2, show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, α3 => -0.5, α5 => 1.0, F => 0.4),
        )
        r_cq_hc = get_steady_states(
            heq_cq,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, α3 => -0.5, α5 => 1.0, F => 0.4),
        )
        @test is_complete(r_cq)
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_cq, 1), _extract_real_all_cap(r_cq_hc, 1)
        )

        @variables t ω γ β α F0 F1 x(t)
        de_dc = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.6^2 * x + β * x^2 + α * x^3 ~ F0 + F1 * cos(ω * t),
            x,
        )
        add_harmonic!(de_dc, x, 0)
        add_harmonic!(de_dc, x, ω)
        heq_dc = get_harmonic_equations(de_dc)
        r_dc = get_steady_states(
            heq_dc,
            ContractiveReduction(; max_active=2, show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, β => 0.4, α => 1.0, F0 => 0.2, F1 => 0.3),
        )
        r_dc_hc = get_steady_states(
            heq_dc,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, β => 0.4, α => 1.0, F0 => 0.2, F1 => 0.3),
        )
        @test is_complete(r_dc)
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_dc, 1), _extract_real_all_cap(r_dc_hc, 1)
        )
    end

    @testset "KPO, 2D PhysicalOnly Sweep, Macro-Slab LMI, & Sparse Lanczos N=50" begin
        @variables t ω γ α λ F x(t)
        de_kpo = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + (1.0^2 - λ * cos(2 * ω * t)) * x + α * x^3 ~
            F * cos(ω * t),
            x,
        )
        add_harmonic!(de_kpo, x, ω)
        heq_kpo = get_harmonic_equations(de_kpo)
        r_kpo_c = get_steady_states(
            heq_kpo,
            ContractiveReduction(; max_active=1, show_progress=false),
            OrderedDict(ω => [1.03]),
            OrderedDict(γ => 0.04, α => 1.0, λ => 0.25, F => 0.02),
        )
        r_kpo_hc = get_steady_states(
            heq_kpo,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.03]),
            OrderedDict(γ => 0.04, α => 1.0, λ => 0.25, F => 0.02),
        )
        @test is_complete(r_kpo_c)
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_kpo_c, 1), _extract_real_all_cap(r_kpo_hc, 1)
        )

        @variables t ω γ α F x(t)
        de_sw = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.0^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(de_sw, x, ω)
        heq_sw = get_harmonic_equations(de_sw)
        r_2d_sw = get_steady_states(
            heq_sw,
            ContractiveReduction(; max_active=1, show_progress=false),
            OrderedDict(ω => collect(range(0.85, 1.2, 6)), F => [0.05, 0.12]),
            OrderedDict(γ => 0.05, α => 1.0),
        )
        @test is_complete(r_2d_sw)
        @test size(r_2d_sw.solutions) == (6, 2)
        @test length(r_2d_sw.solutions[1, 1]) == 1
        @test any(ps -> length(ps) == 3, r_2d_sw.solutions)

        N_big = 50
        @variables t ω γ α J F
        xs_big = [declare_variable("xb$i", t) for i in 1:N_big]
        eqs_big = [
            d(xs_big[i], t, 2) +
            γ * d(xs_big[i], t) +
            (1.6 + 0.01 * mod(i, 5))^2 * xs_big[i] +
            α * xs_big[i]^3 +
            (i > 1 ? J * xs_big[i - 1] : 0) +
            (i < N_big ? J * xs_big[i + 1] : 0) ~ F * cos(ω * t) for i in 1:N_big
        ]
        de_big = DifferentialEquation(eqs_big, xs_big)
        for xi in xs_big
            add_harmonic!(de_big, xi, ω)
        end
        heq_big = get_harmonic_equations(de_big)
        r_big = get_steady_states(
            heq_big,
            ContractiveReduction(; max_active=0, show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.2, α => 1.0, J => 0.05, F => 0.2);
            sorting=NoSorting(),
        )
        @test is_complete(r_big)
        @test certificate(r_big).level == CompletenessLevel.CERTIFIED_CAP
        @test length(r_big.solutions[1]) == 1
    end

    @testset "Hybrid Sparse-Lattice+Bus & Block-Diagonal Cavity-Bus Star" begin
        # 1. Hybrid Sparse Chain + Attractive Collective Bus (N = 16, J_bus = -0.22)
        N_hyb = 16
        @variables t ω γ α J_nn J_bus F
        xh = [declare_variable("xh$i", t) for i in 1:N_hyb]
        eqs_hyb = [
            d(xh[i], t, 2) +
            γ * d(xh[i], t) +
            1.45^2 * xh[i] +
            α * xh[i]^3 +
            (i > 1 ? J_nn * xh[i - 1] : 0) +
            (i < N_hyb ? J_nn * xh[i + 1] : 0) +
            J_bus * sum(xh[j] for j in 1:N_hyb if j != i) ~ F * cos(ω * t) for i in 1:N_hyb
        ]
        de_hyb = DifferentialEquation(eqs_hyb, xh)
        for xi in xh
            add_harmonic!(de_hyb, xi, ω)
        end
        heq_hyb = get_harmonic_equations(de_hyb)
        r_hyb = get_steady_states(
            heq_hyb,
            ContractiveReduction(; max_active=2, show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.2, α => 1.0, J_nn => 0.05, J_bus => -0.22, F => 0.15);
            sorting=NoSorting(),
        )
        @test is_complete(r_hyb)
        @test certificate(r_hyb).level == CompletenessLevel.CERTIFIED_CAP
        @test certificate(r_hyb).method == "contractive_hybrid_bus_schur"
        @test length(r_hyb.solutions[1]) >= 1

        # 2. Explicit Linear Cavity Hub + Bistable Duffing Star (DecoupledFiberEliminator)
        @variables t ω γc γ α g F
        @variables cav(t) o1(t) o2(t) o3(t)
        vars_star = [cav, o1, o2, o3]
        eqs_star = [
            d(cav, t, 2) + γc * d(cav, t) + 1.5^2 * cav + g * (o1 + o2 + o3) ~ 0,
            d(o1, t, 2) + γ * d(o1, t) + 1.0^2 * o1 + α * o1^3 + g * cav ~ F * cos(ω * t),
            d(o2, t, 2) + γ * d(o2, t) + 1.02^2 * o2 + α * o2^3 + g * cav ~ F * cos(ω * t),
            d(o3, t, 2) + γ * d(o3, t) + 1.6^2 * o3 + α * o3^3 + g * cav ~ F * cos(ω * t),
        ]
        de_star = DifferentialEquation(eqs_star, vars_star)
        for vi in vars_star
            add_harmonic!(de_star, vi, ω)
        end
        heq_star = get_harmonic_equations(de_star)
        r_star_c = get_steady_states(
            heq_star,
            ContractiveReduction(; max_active=1, show_progress=false),
            OrderedDict(ω => [1.12]),
            OrderedDict(γc => 0.25, γ => 0.04, α => 1.0, g => 0.04, F => 0.04);
            sorting=NoSorting(),
        )
        r_star_hc = get_steady_states(
            heq_star,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.12]),
            OrderedDict(γc => 0.25, γ => 0.04, α => 1.0, g => 0.04, F => 0.04);
            sorting=NoSorting(),
        )
        @test is_complete(r_star_c)
        @test certificate(r_star_c).level == CompletenessLevel.CERTIFIED_CAP
        @test certificate(r_star_c).method == "contractive_decoupled_bus"
        @test length(r_star_c.solutions[1]) == 9
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_star_c, 1), _extract_real_all_cap(r_star_hc, 1)
        )
    end
end
