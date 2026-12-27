using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState:
    OrderedDict,
    CompletenessLevel,
    CompletenessCertificate,
    PhysicalPointSolutions,
    certificate,
    branch_count,
    get_branch,
    declare_variable
using HomotopyContinuation: HomotopyContinuation as HC
using Random: MersenneTwister
using Test

function _same_real_set(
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

function _extract_real_all(res, idx::Int; im_tol::Float64=1e-5)::Vector{Vector{Float64}}
    out = Vector{Float64}[]
    for s in res.solutions[idx]
        if all(c -> isfinite(c) && abs(imag(c)) < im_tol, s)
            push!(out, Float64[real(c) for c in s])
        end
    end
    return HarmonicSteadyState._dedup_real_solutions!(out; tol=1e-5)
end

function _extract_real_phys(res, idx::Int)::Vector{Vector{Float64}}
    ps = res.solutions[idx]
    return [Vector{Float64}(ps[s]) for s in 1:length(ps)]
end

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

    # Exact physical & stable counts match AllSolutions across the entire sweep (including folds!)
    @test phase_diagram(res_phys; class="physical") ==
        phase_diagram(res_all; class="physical")
    @test phase_diagram(res_phys; class="stable") == phase_diagram(res_all; class="stable")

    # Verify all 5 branch-indexed accessors stay consistent across fold births/deaths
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

    # transform_solutions & get_solutions & get_branches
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

@testset "Solver 1: AutoStart (ProductStart, Tree-Cut BP, Cross-Kerr, Chiral DAG, S_N Clique, U(1))" begin
    @testset "N=4 KPO Lazy ProductStart (5^4 = 625) + PhysicalOnly streaming" begin
        @variables t ω γ α λ J
        @variables x1(t) x2(t) x3(t) x4(t)
        xs = [x1, x2, x3, x4]
        ω0s = [1.0, 1.03, 0.98, 1.02]
        eqs = [
            d(xs[i], t, 2) +
            γ * d(xs[i], t) +
            ω0s[i]^2 * (1 - λ * cos(2 * ω * t)) * xs[i] +
            α * xs[i]^3 - J * ((i > 1 ? xs[i - 1] : 0) + (i < 4 ? xs[i + 1] : 0)) ~ 0 for
            i in 1:4
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, λ => 0.08, J => 0.015)
        varied = OrderedDict(ω => [1.01])

        r_auto = get_steady_states(
            heq,
            WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        r_ref = get_steady_states(
            heq,
            WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_auto)
        @test startswith(certificate(r_auto).method, "auto_product_5^4")
        @test _same_real_set(_extract_real_phys(r_auto, 1), _extract_real_all(r_ref, 1))
    end

    @testset "N=4 Driven Duffing Chain Tree-Cut DP Boundary-Pump" begin
        @variables t ω γ α F J
        @variables x1(t) x2(t) x3(t) x4(t)
        xs = [x1, x2, x3, x4]
        ω0s = [1.0, 1.02, 0.99, 1.01]
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + ω0s[i]^2 * xs[i] + α * xs[i]^3 -
            J * ((i > 1 ? xs[i - 1] : 0) + (i < 4 ? xs[i + 1] : 0)) ~ F * cos(ω * t) for
            i in 1:4
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.05, α => 1.0, F => 0.08, J => 0.02)
        varied = OrderedDict(ω => [1.08])

        r_auto = get_steady_states(
            heq,
            WarmUp(
                AutoStart(; max_block_size=2); show_progress=false, storage=PhysicalOnly()
            ),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        r_ref = get_steady_states(
            heq,
            WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_auto)
        @test startswith(certificate(r_auto).method, "auto_tree_cut_bp")
        @test _same_real_set(_extract_real_phys(r_auto, 1), _extract_real_all(r_ref, 1))
    end

    @testset "Chiral N=10 Unidirectional Duffing Chain (Atom-Contracted Tarjan SCC DAG)" begin
        N = 10
        @variables t ω γ α F J
        xs = [declare_variable("xc_$i", t) for i in 1:N]
        # Sites 1..3 bistable (3 real roots each -> 27), sites 4..10 monostable -> 27 exact real roots!
        eqs = [
            d(xs[i], t, 2) +
            γ * d(xs[i], t) +
            (i <= 3 ? 0.92 : 1.35)^2 * xs[i] +
            α * xs[i]^3 - (i > 1 ? J * xs[i - 1] : 0) ~ F * cos(ω * t) for i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, F => 0.035, J => 0.015)
        varied = OrderedDict(ω => [1.05])

        r_dag = get_steady_states(
            heq,
            WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_dag)
        @test startswith(certificate(r_dag).method, "auto_scc_dag_10sccs")
        @test certificate(r_dag).paths_tracked < 1000 # vs 3^10 = 59,049 full complex paths!
        @test length(r_dag.solutions[1]) == 27
    end

    @testset "Symmetric S_8 All-to-All Duffing Clique (Cluster Collapse)" begin
        N = 8
        @variables t ω γ α F J
        xs = [declare_variable("xs_$i", t) for i in 1:N]
        s_all = sum(xs)
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + 1.0^2 * xs[i] + α * xs[i]^3 -
            J * (s_all - xs[i]) ~ F * cos(ω * t) for i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, F => 0.035, J => 0.003)
        varied = OrderedDict(ω => [1.12])

        r_sn = get_steady_states(
            heq,
            WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_sn)
        @test certificate(r_sn).method == "auto_sn_cluster_collapse_N8"
        ps = r_sn.solutions[1]
        @test length(ps) >= 3
        @test !isempty(ps.orbit_sizes)
        # Sum of orbit sizes counts total symmetry-expanded real roots (3^8 = 6561 for weak J)
        @test sum(ps.orbit_sizes) == 3^N
    end

    @testset "Generalized U(1) Charge Nullspace Guard" begin
        @variables t μ ω0 ω_lc x(t)
        de = DifferentialEquation(d(x, t, 2) - μ * (1 - x^2) * d(x, t) + ω0^2 * x ~ 0, x)
        add_harmonic!(de, x, ω_lc)
        add_harmonic!(de, x, 3 * ω_lc)
        heq = get_harmonic_equations(de)
        prob = HarmonicSteadyState.HomotopyContinuationProblem(
            heq, OrderedDict(μ => [0.5]), OrderedDict(ω0 => 1.0, ω_lc => 1.0)
        )
        wcache = HarmonicSteadyState._build_wirtinger_cache(
            prob, AutoCoordinates(), ComplexF64[0.5 + 0.1im, 1.0 + 0.1im, 1.0 + 0.1im]
        )
        @test !isempty(wcache.u1_charges)
        # Multi-harmonic [1w, 3w] charge vector has ratio 3:1!
        q = first(wcache.u1_charges)
        @test length(q) == 2
        @test abs(q[2] / q[1]) == 3 || abs(q[1] / q[2]) == 3
    end
end

@testset "Solver 2: ContractiveReduction (Certified Real CAP Engine)" begin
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

    @testset "N=4 Disordered Bistable Chain (m=2): 100% Cross-Validation vs Full HC v3" begin
        N = 4
        @variables t ω γ α J F
        xs = [declare_variable("xb_$i", t) for i in 1:N]
        # Sites 1 and 3 bistable (ω0 < ω), sites 2 and 4 passive (ω0 > ω)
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
        @test _same_real_set(_extract_real_phys(r_cap, 1), _extract_real_all(r_hc, 1))
    end

    @testset "N=20 Disordered Non-Reciprocal Chain (m=2, 40 Real Vars, CERTIFIED_CAP)" begin
        N = 20
        rng = MersenneTwister(202)
        @variables t ω γ α F
        xs = [declare_variable("xnr_$i", t) for i in 1:N]
        ω0s = [i in (6, 14) ? 0.91 : (1.30 + 0.25 * rand(rng)) for i in 1:N]
        # Strongly non-reciprocal coupling: J_fwd = 0.08, J_bwd = 0.008 (10x ratio -> Sinkhorn!)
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

    @testset "Van der Pol Nonlinear Damping (Global Uniqueness at Negative Detuning!)" begin
        # eta*omega >= sqrt(3)*alpha suppresses bistability for ALL detunings delta < 0!
        @variables t ω γ η α F x(t)
        de = DifferentialEquation(
            d(x, t, 2) + (γ + η * x^2) * d(x, t) + 0.8^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(de, x, ω)
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.1, η => 2.0, α => 1.0, F => 0.5)
        varied = OrderedDict(ω => [1.2]) # negative detuning 0.8^2 - 1.2^2 = -0.8 < 0!

        r_vdp = get_steady_states(
            heq, ContractiveReduction(; max_active=0, show_progress=false), varied, fixed
        )
        r_hc = get_steady_states(
            heq, WarmUp(Polyhedral(); show_progress=false), varied, fixed
        )
        @test is_complete(r_vdp)
        @test certificate(r_vdp).method == "contractive_global_m0"
        @test _same_real_set(_extract_real_phys(r_vdp, 1), _extract_real_all(r_hc, 1))
    end

    @testset "Competing Cubic-Quintic (cos(phi) > 2/3 Exact Shift) & H=[0,1] DC+1w" begin
        # Competing cubic-quintic: alpha3 < 0, alpha5 > 0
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
        @test _same_real_set(_extract_real_phys(r_cq, 1), _extract_real_all(r_cq_hc, 1))

        # H = [0, 1] (DC + 1w) with quadratic beta*x^2 + cubic alpha*x^3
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
        @test _same_real_set(_extract_real_phys(r_dc, 1), _extract_real_all(r_dc_hc, 1))
    end
end
