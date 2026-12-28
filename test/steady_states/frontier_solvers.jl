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
        @test occursin("product_5^4", certificate(r_auto).method)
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

    @testset "Solver 1: Pure Cross-Kerr (3^N), max_paths Guard, & Permuted-Eq Hopcroft-Karp SCC" begin
        # 1. Pure Cross-Kerr (incommensurate multi-frequency drives on 1 oscillator -> 2 pairs = 3^2 = 9 paths)
        @variables t ω1 ω2 γ α F1 F2 x(t)
        de_ck = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.0^2 * x + α * x^3 ~
            F1 * cos(ω1 * t) + F2 * cos(ω2 * t),
            x,
        )
        add_harmonic!(de_ck, x, ω1)
        add_harmonic!(de_ck, x, ω2)
        heq_ck = get_harmonic_equations(de_ck)
        r_ck = get_steady_states(
            heq_ck,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω1 => [1.05]),
            OrderedDict(ω2 => 1.37, γ => 0.05, α => 1.0, F1 => 0.15, F2 => 0.12),
        )
        r_ck_ref = get_steady_states(
            heq_ck,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω1 => [1.05]),
            OrderedDict(ω2 => 1.37, γ => 0.05, α => 1.0, F1 => 0.15, F2 => 0.12),
        )
        @test is_complete(r_ck)
        @test startswith(certificate(r_ck).method, "auto_product_cross_kerr")
        @test certificate(r_ck).paths_tracked == 9
        @test _same_real_set(_extract_real_phys(r_ck, 1), _extract_real_all(r_ck_ref, 1))

        # 2. Honest AutoStart(; max_paths=...) INCOMPLETE guard
        @variables t ω γ α λ J F
        @variables x1(t) x2(t) x3(t) x4(t)
        xs4 = [x1, x2, x3, x4]
        eqs4 = [
            d(xs4[i], t, 2) +
            γ * d(xs4[i], t) +
            (1.0^2 - λ * cos(2 * ω * t)) * xs4[i] +
            α * xs4[i]^3 +
            (i > 1 ? J * xs4[i - 1] : 0) +
            (i < 4 ? J * xs4[i + 1] : 0) ~ F * cos(ω * t) for i in 1:4
        ]
        de4 = DifferentialEquation(eqs4, xs4)
        for xi in xs4
            add_harmonic!(de4, xi, ω)
        end
        heq4 = get_harmonic_equations(de4)
        r_cap = @test_logs (:warn, r"max_paths") get_steady_states(
            heq4,
            WarmUp(AutoStart(; max_paths=100); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, α => 1.0, λ => 0.3, J => 0.05, F => 0.02),
        )
        @test !is_complete(r_cap)
        @test certificate(r_cap).level == CompletenessLevel.INCOMPLETE
        @test certificate(r_cap).method == "auto_exceeds_max_paths"

        # 3. Permuted-equation chiral DAG (Hopcroft-Karp recovers exact 4 SCCs!)
        @variables t ω γ α J F
        @variables y1(t) y2(t) y3(t) y4(t)
        ys4 = [y1, y2, y3, y4]
        eqs_ch = [
            d(ys4[i], t, 2) +
            γ * d(ys4[i], t) +
            (1.0 + 0.05 * i)^2 * ys4[i] +
            α * ys4[i]^3 ~ F * cos(ω * t) + (i > 1 ? J * ys4[i - 1] : 0) for i in 1:4
        ]
        de_ch = DifferentialEquation(eqs_ch, ys4)
        for yi in ys4
            add_harmonic!(de_ch, yi, ω)
        end
        heq_ch = get_harmonic_equations(de_ch)
        prob_ch = HarmonicSteadyState.HomotopyContinuationProblem(
            heq_ch,
            OrderedDict(ω => [1.1]),
            OrderedDict(γ => 0.05, α => 1.0, J => 0.15, F => 0.12),
        )
        # Reverse oscillator equation pairs to test permutation-invariant Hopcroft-Karp matching
        perm_eqs = [7, 8, 5, 6, 3, 4, 1, 2]
        sys_perm = HC.System(
            HC.expressions(prob_ch.system)[perm_eqs];
            variables=collect(HC.variables(prob_ch.system)),
            parameters=collect(HC.parameters(prob_ch.system)),
        )
        wt_ch = HarmonicSteadyState._wirtinger_transform(prob_ch, AutoCoordinates())
        fixed_p = HC.fix_parameters(sys_perm, ComplexF64[1.1, 0.05, 1.0, 0.15, 0.12])
        zw_p, used_p = HarmonicSteadyState._apply_wirtinger(
            fixed_p, wt_ch, AutoCoordinates()
        )
        @test used_p
        sccs_perm = HarmonicSteadyState._atom_contracted_sccs(zw_p, wt_ch)
        @test length(sccs_perm) == 4
    end

    @testset "Solver 1: Fill-Safe Linear Schur, S_1 x S_{N-1} Defect Clique, Z_2 & C_N Equivariance" begin
        # 1. Fill-Safe Linear Schur: 4 linear bath modes coupled to 2 nonlinear Duffings
        @variables t ω γ α J F
        @variables q1(t) q2(t) b1(t) b2(t) b3(t) b4(t)
        all_q = [q1, q2, b1, b2, b3, b4]
        eqs_ls = [
            d(q1, t, 2) + γ * d(q1, t) + 1.0^2 * q1 + α * q1^3 + J * b1 + J * q2 ~
            F * cos(ω * t),
            d(q2, t, 2) + γ * d(q2, t) + 1.05^2 * q2 + α * q2^3 + J * b2 + J * q1 ~
            F * cos(ω * t),
            d(b1, t, 2) + 0.2 * d(b1, t) + 1.3^2 * b1 + J * q1 + J * b3 ~ 0,
            d(b2, t, 2) + 0.2 * d(b2, t) + 1.4^2 * b2 + J * q2 + J * b4 ~ 0,
            d(b3, t, 2) + 0.2 * d(b3, t) + 1.5^2 * b3 + J * b1 ~ 0,
            d(b4, t, 2) + 0.2 * d(b4, t) + 1.6^2 * b4 + J * b2 ~ 0,
        ]
        de_ls = DifferentialEquation(eqs_ls, all_q)
        for q in all_q
            add_harmonic!(de_ls, q, ω)
        end
        heq_ls = get_harmonic_equations(de_ls)
        r_ls = get_steady_states(
            heq_ls,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.1]),
            OrderedDict(γ => 0.05, α => 1.0, J => 0.1, F => 0.15),
        )
        r_ls_ref = get_steady_states(
            heq_ls,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.1]),
            OrderedDict(γ => 0.05, α => 1.0, J => 0.1, F => 0.15),
        )
        @test is_complete(r_ls)
        @test startswith(certificate(r_ls).method, "auto_linear_schur_")
        @test _same_real_set(_extract_real_phys(r_ls, 1), _extract_real_all(r_ls_ref, 1))

        # 2. S_1 x S_{N-1} Defect Clique (1 detuned defect + 6 identical all-to-all Duffings)
        N_def = 7
        @variables t ω γ α J F
        x_def = [declare_variable("xd$i", t) for i in 1:N_def]
        eqs_def = [
            d(x_def[i], t, 2) +
            γ * d(x_def[i], t) +
            (i == 1 ? 1.25^2 : 1.0^2) * x_def[i] +
            α * x_def[i]^3 +
            J * sum(x_def[j] for j in 1:N_def if j != i) ~ F * cos(ω * t) for i in 1:N_def
        ]
        de_def = DifferentialEquation(eqs_def, x_def)
        for xi in x_def
            add_harmonic!(de_def, xi, ω)
        end
        heq_def = get_harmonic_equations(de_def)
        r_def = get_steady_states(
            heq_def,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.12]),
            OrderedDict(γ => 0.02, α => 1.0, J => -0.01, F => 0.035),
            sorting=NoSorting(),
        )
        @test is_complete(r_def)
        @test certificate(r_def).method == "auto_sc_sn_cluster_collapse_1+6"
        # Defect site 1 + 6 identical bistable sites coupled at J = -0.01 -> >= 3^6 real roots!
        @test sum(r_def.solutions[1].orbit_sizes) >= 3^6

        # 3. Lazy Z_2 Half-Range ProductStart (undriven 4-KPO chain: tracks 313 vs 625 paths!)
        @variables t ω γ α λ J
        @variables k1(t) k2(t) k3(t) k4(t)
        ks4 = [k1, k2, k3, k4]
        eqs_z2 = [
            d(ks4[i], t, 2) +
            γ * d(ks4[i], t) +
            ((1.0 + 0.03 * i)^2 - λ * cos(2 * ω * t)) * ks4[i] +
            α * ks4[i]^3 +
            (i > 1 ? J * ks4[i - 1] : 0) +
            (i < 4 ? J * ks4[i + 1] : 0) ~ 0 for i in 1:4
        ]
        de_z2 = DifferentialEquation(eqs_z2, ks4)
        for ki in ks4
            add_harmonic!(de_z2, ki, ω)
        end
        heq_z2 = get_harmonic_equations(de_z2)
        r_z2 = get_steady_states(
            heq_z2,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, λ => 0.25, J => 0.03),
            sorting=NoSorting(),
        )
        r_z2_ref = get_steady_states(
            heq_z2,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, λ => 0.25, J => 0.03),
            sorting=NoSorting(),
        )
        @test is_complete(r_z2)
        @test certificate(r_z2).method == "auto_z2_product_5^4"
        @test certificate(r_z2).paths_tracked == 313
        @test _same_real_set(_extract_real_phys(r_z2, 1), _extract_real_all(r_z2_ref, 1))

        # 4. C_N Cyclic Ring Equivariant Necklace ProductStart (driven 4-KPO ring!)
        @variables t ω γ α λ J F
        @variables c1(t) c2(t) c3(t) c4(t)
        cs4 = [c1, c2, c3, c4]
        eqs_cn = [
            d(cs4[i], t, 2) +
            γ * d(cs4[i], t) +
            (1.0^2 - λ * cos(2 * ω * t)) * cs4[i] +
            α * cs4[i]^3 +
            J * (cs4[mod1(i - 1, 4)] + cs4[mod1(i + 1, 4)]) ~ F * cos(ω * t) for i in 1:4
        ]
        de_cn = DifferentialEquation(eqs_cn, cs4)
        for ci in cs4
            add_harmonic!(de_cn, ci, ω)
        end
        heq_cn = get_harmonic_equations(de_cn)
        r_cn = get_steady_states(
            heq_cn,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, λ => 0.22, J => 0.02, F => 0.02),
            sorting=NoSorting(),
        )
        r_cn_ref = get_steady_states(
            heq_cn,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, λ => 0.22, J => 0.02, F => 0.02),
            sorting=NoSorting(),
        )
        @test is_complete(r_cn)
        @test certificate(r_cn).method == "auto_cn_product_5^4"
        @test certificate(r_cn).paths_tracked < 200 # 165 necklaces vs 625 total!
        @test sum(r_cn.solutions[1].orbit_sizes) == length(_extract_real_all(r_cn_ref, 1))
    end

    @testset "Solver 2: KPO, 2D PhysicalOnly Sweep, Macro-Slab LMI, & Sparse Lanczos N=60" begin
        # 1. KPO with parametric pump in ContractiveReduction (exact parity vs Polyhedral)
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
        @test _same_real_set(_extract_real_phys(r_kpo_c, 1), _extract_real_all(r_kpo_hc, 1))

        # 2. Macro-Slab LMI sweep + 2D PhysicalOnly sweep sorting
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

        # 3. Sparse Lanczos LMI path (N = 50 -> nU = 100 > 80)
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
            OrderedDict(γ => 0.2, α => 1.0, J => 0.05, F => 0.2),
            sorting=NoSorting(),
        )
        @test is_complete(r_big)
        @test certificate(r_big).level == CompletenessLevel.CERTIFIED_CAP
        @test length(r_big.solutions[1]) == 1
    end

    @testset "Solver 2: Hybrid Sparse-Lattice+Bus & Regime IIa Cavity-Bus Star (DecoupledFiber)" begin
        # 1. Hybrid Sparse Chain + Attractive Collective Bus (N = 16, J_bus = -0.22)
        # Standard LMI fails due to O(N) negative collective eigenvalue (-15*0.22 = -3.30);
        # automatic bus-lift exposes the sparse chain and certifies CERTIFIED_CAP!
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
            OrderedDict(γ => 0.2, α => 1.0, J_nn => 0.05, J_bus => -0.22, F => 0.15),
            sorting=NoSorting(),
        )
        @test is_complete(r_hyb)
        @test certificate(r_hyb).level == CompletenessLevel.CERTIFIED_CAP
        @test certificate(r_hyb).method == "contractive_hybrid_bus_schur"
        @test length(r_hyb.solutions[1]) >= 1

        # 2. Regime IIa: Explicit Linear Cavity Hub + Bistable Duffing Star (DecoupledFiberEliminator!)
        # 1 linear cavity mode c coupled to 3 Duffing oscillators (2 bistable, 1 monostable),
        # with max_active = 1 so standard MonotoneBath cannot hold (hub + 2 bistable = 3 > 1)!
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
            OrderedDict(γc => 0.25, γ => 0.04, α => 1.0, g => 0.04, F => 0.04),
            sorting=NoSorting(),
        )
        r_star_hc = get_steady_states(
            heq_star,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.12]),
            OrderedDict(γc => 0.25, γ => 0.04, α => 1.0, g => 0.04, F => 0.04),
            sorting=NoSorting(),
        )
        @test is_complete(r_star_c)
        @test certificate(r_star_c).level == CompletenessLevel.CERTIFIED_CAP
        @test certificate(r_star_c).method == "contractive_decoupled_bus"
        @test length(r_star_c.solutions[1]) == 9
        @test _same_real_set(
            _extract_real_phys(r_star_c, 1), _extract_real_all(r_star_hc, 1)
        )
    end
end
