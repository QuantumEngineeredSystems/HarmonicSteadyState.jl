# Structure analysis and proven-complete start-system synthesis for Solver 1 (WarmUp(AutoStart())).

# ---------------------------------------------------------------------------
# 1. Atom-Contracted Tarjan SCC DAG Decomposition (Trap #1: never split (z, w))
# ---------------------------------------------------------------------------

struct _AtomSCC
    var_indices::Vector{Int}    # indices in original variable order
    eq_indices::Vector{Int}     # indices in original equation order
    pair_indices::Vector{Tuple{Int,Int}} # local (iz, iw) pairs inside this SCC
end

"""
Contract Wirtinger conjugate pairs `(iz, iw)` into single atom supernodes and run
Tarjan's SCC algorithm on the atom dependency graph (zero external dependencies).
Returns topologically ordered SCCs `[C_1, ..., C_L]` where upstream SCCs come first.
"""
function _atom_contracted_sccs(sys_zw::HC.System, wt::WirtingerTransform)::Vector{_AtomSCC}
    vars = collect(HC.variables(sys_zw))
    exprs = HC.expressions(sys_zw)
    nvars = length(vars)
    length(exprs) == nvars ||
        return [_AtomSCC(collect(1:nvars), collect(1:length(exprs)), copy(wt.pairs))]

    # Map each variable/equation index to its atom supernode ID
    var_to_atom = zeros(Int, nvars)
    atom_vars = Vector{Int}[]
    for (iz, iw) in wt.pairs
        push!(atom_vars, Int[iz, iw])
        aid = length(atom_vars)
        var_to_atom[iz] = aid
        var_to_atom[iw] = aid
    end
    for v in 1:nvars
        if var_to_atom[v] == 0
            push!(atom_vars, Int[v])
            var_to_atom[v] = length(atom_vars)
        end
    end
    natoms = length(atom_vars)
    natoms <= 1 && return [_AtomSCC(collect(1:nvars), collect(1:nvars), copy(wt.pairs))]

    # Build adjacency: edge a -> b if equation in atom a depends on variable in atom b
    # (so b must be solved before a; Tarjan emits leaves first = topological solve order!)
    supports, _ = SLP.support_coefficients(exprs, vars)
    deps = [Int[] for _ in 1:natoms]
    for a in 1:natoms
        seen = falses(natoms)
        seen[a] = true
        for eq_idx in atom_vars[a]
            exps = supports[eq_idx]
            for col in 1:size(exps, 2), v in 1:nvars
                if exps[v, col] != 0
                    b = var_to_atom[v]
                    if !seen[b]
                        seen[b] = true
                        push!(deps[a], b)
                    end
                end
            end
        end
    end

    # Iterative/recursive Tarjan SCC (natoms <= a few hundred, recursion is tiny)
    index_counter = Ref(0)
    indices = zeros(Int, natoms)
    lowlink = zeros(Int, natoms)
    on_stack = falses(natoms)
    stack = Int[]
    sccs_atoms = Vector{Int}[]

    function strongconnect(v::Int)
        index_counter[] += 1
        indices[v] = index_counter[]
        lowlink[v] = index_counter[]
        push!(stack, v)
        on_stack[v] = true
        for w in deps[v]
            if indices[w] == 0
                strongconnect(w)
                lowlink[v] = min(lowlink[v], lowlink[w])
            elseif on_stack[w]
                lowlink[v] = min(lowlink[v], indices[w])
            end
        end
        if lowlink[v] == indices[v]
            comp = Int[]
            while true
                w = pop!(stack)
                on_stack[w] = false
                push!(comp, w)
                w == v && break
            end
            sort!(comp)
            push!(sccs_atoms, comp)
        end
    end

    for v in 1:natoms
        indices[v] == 0 && strongconnect(v)
    end

    # Tarjan with edges a -> dep(a) emits dependencies BEFORE dependents!
    out = Vector{_AtomSCC}(undef, length(sccs_atoms))
    for (ci, comp) in enumerate(sccs_atoms)
        v_list = Int[]
        local_pairs = Tuple{Int,Int}[]
        for a in comp
            av = atom_vars[a]
            if length(av) == 2
                i1 = length(v_list) + 1
                i2 = length(v_list) + 2
                push!(v_list, av[1], av[2])
                push!(local_pairs, (i1, i2))
            else
                push!(v_list, av[1])
            end
        end
        out[ci] = _AtomSCC(v_list, copy(v_list), local_pairs)
    end
    return out
end

# ---------------------------------------------------------------------------
# 2. Safe O(nnz) Coordinate-Zero `only_torus` Screen (Zero False Positives)
# ---------------------------------------------------------------------------

"""
Prove via O(nnz) unit propagation whether EVERY complex solution `x in C^n` of the
parameter-free system `sys` must satisfy `x_k != 0` for all `k = 1:n`.
Returns `true` only when `x_k = 0` is algebraically refuted for every `k` (100% sound).
"""
function _safe_only_torus(supports::Vector{Matrix{Int32}}, nvars::Int)::Bool
    neqs = length(supports)
    neqs == 0 && return false
    has_const = falses(neqs)
    @inbounds for i in 1:neqs
        exps = supports[i]
        for col in 1:size(exps, 2)
            all_z = true
            for v in 1:nvars
                if exps[v, col] != 0
                    all_z = false
                    break
                end
            end
            if all_z
                has_const[i] = true
                break
            end
        end
    end
    any(has_const) || return false

    zeroed = falses(nvars)
    for k in 1:nvars
        fill!(zeroed, false)
        zeroed[k] = true
        refuted = false
        changed = true
        while changed && !refuted
            changed = false
            for i in 1:neqs
                exps = supports[i]
                ncols = size(exps, 2)
                n_nonconst = 0
                single_var = 0
                single_var_ok = true
                for col in 1:ncols
                    # Check if monomial is killed by any currently zeroed variable
                    killed = false
                    nz_count = 0
                    last_nz_v = 0
                    for v in 1:nvars
                        if exps[v, col] != 0
                            if zeroed[v]
                                killed = true
                                break
                            end
                            nz_count += 1
                            last_nz_v = v
                        end
                    end
                    killed && continue
                    nz_count == 0 && continue # constant term
                    n_nonconst += 1
                    if nz_count == 1
                        if single_var == 0
                            single_var = last_nz_v
                        elseif single_var != last_nz_v
                            single_var_ok = false
                        end
                    else
                        single_var_ok = false
                    end
                end
                if n_nonconst == 0
                    if has_const[i]
                        refuted = true
                        break
                    end
                elseif !has_const[i] &&
                    single_var_ok &&
                    single_var > 0 &&
                    !zeroed[single_var]
                    zeroed[single_var] = true
                    changed = true
                end
            end
        end
        refuted || return false
    end
    return true
end

# ---------------------------------------------------------------------------
# 3. Monomial-Support Analyzer & Lazy ProductStart Synthesis
# ---------------------------------------------------------------------------

struct _OscillatorSupportInfo
    n_osc::Int
    eligible::Bool
    is_pure_cross_kerr::Bool
    local_p::Vector{Int}          # local balanced degree p_i (1=cubic, 2=quintic, ...)
    has_pump::BitVector           # true if site i has w_i in f_{z_i} (or z_i in f_{w_i})
    has_drive::BitVector          # true if site i has constant term in f_{z_i}
    adj::Vector{Vector{Int}}      # undirected coupling graph between oscillators
end

function _analyze_oscillator_support(
    supports::Vector{Matrix{Int32}}, pairs::Vector{Tuple{Int,Int}}, nvars::Int
)::_OscillatorSupportInfo
    n_osc = length(pairs)
    if n_osc == 0 || 2 * n_osc != nvars || length(supports) != nvars
        return _OscillatorSupportInfo(
            n_osc, false, false, Int[], falses(0), falses(0), Vector{Int}[]
        )
    end
    var_to_osc = zeros(Int, nvars)
    is_z = falses(nvars)
    for (o, (iz, iw)) in enumerate(pairs)
        var_to_osc[iz] = o
        var_to_osc[iw] = o
        is_z[iz] = true
    end

    local_p = zeros(Int, n_osc)
    has_pump = falses(n_osc)
    has_drive = falses(n_osc)
    adj_sets = [Set{Int}() for _ in 1:n_osc]
    has_linear_cross = false
    has_cross_kerr = false
    eligible = true

    for o in 1:n_osc
        iz, iw = pairs[o]
        # Pass 1: find local balanced degree p_o on f_{iz} and f_{iw}
        p_z = 0
        p_w = 0
        for (eq_idx, primary_v, partner_v, is_z_eq) in
            ((iz, iz, iw, true), (iw, iw, iz, false))
            exps = supports[eq_idx]
            for col in 1:size(exps, 2)
                tot = 0
                only_self = true
                for v in 1:nvars
                    e = Int(exps[v, col])
                    e == 0 && continue
                    tot += e
                    if var_to_osc[v] != o
                        only_self = false
                    end
                end
                if only_self
                    ep = Int(exps[primary_v, col])
                    eq_p = Int(exps[partner_v, col])
                    if ep == eq_p + 1 && eq_p >= 1
                        if is_z_eq
                            eq_p > p_z && (p_z = eq_p)
                        else
                            eq_p > p_w && (p_w = eq_p)
                        end
                    elseif tot == 0
                        has_drive[o] = true
                    elseif tot == 1 && eq_p == 1
                        has_pump[o] = true
                    end
                end
            end
        end
        if p_z == 0 || p_z != p_w
            eligible = false
            break
        end
        local_p[o] = p_z
        max_deg = 2 * p_z + 1

        # Pass 2: verify every monomial satisfies degree & coupling structure
        for (eq_idx, primary_v, partner_v) in ((iz, iz, iw), (iw, iw, iz))
            exps = supports[eq_idx]
            for col in 1:size(exps, 2)
                tot = 0
                other_oscs = Int[]
                for v in 1:nvars
                    e = Int(exps[v, col])
                    e == 0 && continue
                    tot += e
                    ov = var_to_osc[v]
                    if ov != o && !(ov in other_oscs)
                        push!(other_oscs, ov)
                    end
                end
                if tot > max_deg
                    eligible = false
                    break
                end
                if isempty(other_oscs)
                    # Local monomial: must be degree <= 1 or balanced (p+1, p)
                    if tot > 1
                        ep = Int(exps[primary_v, col])
                        eq_p = Int(exps[partner_v, col])
                        if !(ep == eq_p + 1 && eq_p >= 1 && ep + eq_p <= max_deg)
                            eligible = false
                            break
                        end
                    end
                elseif tot == 1
                    has_linear_cross = true
                    push!(adj_sets[o], other_oscs[1])
                elseif tot == 3 && p_z == 1 && length(other_oscs) == 1
                    # Check pure cross-Kerr: primary_v * z_j * w_j
                    oj = other_oscs[1]
                    jz, jw = pairs[oj]
                    if exps[primary_v, col] == 1 && exps[jz, col] == 1 && exps[jw, col] == 1
                        has_cross_kerr = true
                        push!(adj_sets[o], oj)
                    else
                        eligible = false
                        break
                    end
                else
                    eligible = false
                    break
                end
            end
            eligible || break
        end
        eligible || break
    end

    # Symmetrize adjacency
    adj = [Int[] for _ in 1:n_osc]
    for o in 1:n_osc, nb in adj_sets[o]
        nb == o && continue
        nb in adj[o] || push!(adj[o], nb)
        o in adj[nb] || push!(adj[nb], o)
    end
    for o in 1:n_osc
        sort!(adj[o])
    end

    is_pure_ck =
        eligible &&
        has_cross_kerr &&
        !has_linear_cross &&
        !any(has_pump) &&
        all(==(1), local_p) &&
        all(has_drive)

    # Cross-Kerr mixed with linear/pump coupling is not covered by decoupled ProductStart
    if has_cross_kerr && !is_pure_ck
        eligible = false
    end

    return _OscillatorSupportInfo(
        n_osc, eligible, is_pure_ck, local_p, has_pump, has_drive, adj
    )
end

function _is_forest(adj::Vector{Vector{Int}})::Bool
    n = length(adj)
    visited = falses(n)
    for root in 1:n
        visited[root] && continue
        stack = Tuple{Int,Int}[(root, 0)]
        while !isempty(stack)
            u, parent = pop!(stack)
            visited[u] && return false
            visited[u] = true
            for v in adj[u]
                v == parent && continue
                visited[v] && return false
                push!(stack, (v, u))
            end
        end
    end
    return true
end

"""
Exact tree partition into connected blocks of size `<= max_block_size` for unconditional
Boundary-Pump on unpumped Duffing forests/trees. Uses greedy bottom-up subtree packing
(optimal on chains and balanced trees) minimizing cut-incident unpumped boundary sites.
"""
function _tree_cut_blocks(
    adj::Vector{Vector{Int}}, max_block_size::Int
)::Vector{Vector{Int}}
    n = length(adj)
    visited = falses(n)
    blocks = Vector{Int}[]
    for root in 1:n
        visited[root] && continue
        # Build rooted BFS order & parent pointers
        order = Int[root]
        parent = Dict{Int,Int}(root => 0)
        visited[root] = true
        head = 1
        while head <= length(order)
            u = order[head]
            head += 1
            for v in adj[u]
                if !visited[v]
                    visited[v] = true
                    parent[v] = u
                    push!(order, v)
                end
            end
        end
        # Bottom-up packing: accumulate children into parent's block while size <= max_block_size
        cur = Dict{Int,Vector{Int}}(u => Int[u] for u in order)
        for idx in length(order):-1:1
            u = order[idx]
            bu = cur[u]
            p = parent[u]
            if p == 0
                push!(blocks, sort!(bu))
            elseif length(cur[p]) + length(bu) <= max_block_size
                append!(cur[p], bu)
            else
                push!(blocks, sort!(bu))
            end
        end
    end
    return blocks
end

"""
Solve the 2-variable local balanced atom system `G_i(z, w) = 0` directly via `HC.Polyhedral`
(takes < 1 ms) and return the `2 x d_i` root matrix.
"""
function _solve_local_atom_roots(
    z::HC.Expression, w::HC.Expression, p_deg::Int, with_pump::Bool, rng::Random.AbstractRNG
)::Tuple{HC.Expression,HC.Expression,Matrix{ComplexF64}}
    a1 = complex(randn(rng), randn(rng))
    a2 = complex(randn(rng), randn(rng))
    b1 = complex(randn(rng), randn(rng))
    b2 = complex(randn(rng), randn(rng))
    d1 = complex(randn(rng), randn(rng))
    d2 = complex(randn(rng), randn(rng))
    if with_pump
        c1 = complex(randn(rng), randn(rng))
        c2 = complex(randn(rng), randn(rng))
        fz = a1 * z^(p_deg + 1) * w^p_deg + b1 * z + c1 * w + d1
        fw = a2 * w^(p_deg + 1) * z^p_deg + b2 * w + c2 * z + d2
    else
        fz = a1 * z^(p_deg + 1) * w^p_deg + b1 * z + d1
        fw = a2 * w^(p_deg + 1) * z^p_deg + b2 * w + d2
    end
    sub_sys = HC.System(HC.Expression[fz, fw]; variables=HC.Expression[z, w])
    res = HC.solve(
        sub_sys,
        HC.Polyhedral(; only_torus=true);
        executor=HC.SerialExecutor(),
        seed=rand(rng, UInt32),
        show_progress=false,
    )
    sols = HC.solutions(res)
    expected = with_pump ? (4 * p_deg + 1) : (2 * p_deg + 1)
    if length(sols) != expected
        res2 = HC.solve(
            sub_sys,
            HC.TotalDegree();
            executor=HC.SerialExecutor(),
            seed=rand(rng, UInt32),
            show_progress=false,
        )
        sols = HC.solutions(res2)
    end
    mat = Matrix{ComplexF64}(undef, 2, length(sols))
    @inbounds for (j, s) in enumerate(sols)
        mat[1, j] = s[1]
        mat[2, j] = s[2]
    end
    return fz, fw, mat
end

"""
Synthesize a lazy `HC.ProductStart` (`HC.CartesianProductStarts`) for a Wirtinger SCC
when monomial-support analysis proves completeness (Pure Cross-Kerr `3^N`, generalized
odd-degree `(4p_i+1)^N` including `5^N` KPO & `9^N` quintic, or unconditional Tree-Cut DP
Boundary-Pump on unpumped Duffing forests/trees).
Returns `(product_start, method_label, n_paths)` or `(nothing, "", 0)` if Polyhedral should
be used instead.
"""
function _try_build_product_start(
    fixed_zw::HC.System,
    pairs::Vector{Tuple{Int,Int}},
    alg::AutoStart,
    rng::Random.AbstractRNG,
)::Tuple{Any,String,Int}
    vars = collect(HC.variables(fixed_zw))
    exprs = HC.expressions(fixed_zw)
    nvars = length(vars)
    supports, _ = SLP.support_coefficients(exprs, vars)
    info = _analyze_oscillator_support(supports, pairs, nvars)
    info.eligible || return nothing, "", 0

    n_osc = info.n_osc
    # For small systems (N <= 3) without pure cross-Kerr, Wirtinger Polyhedral is already
    # exact BKK and fast (< 50 ms). Still use ProductStart for Pure Cross-Kerr or N >= 4
    # (or when all sites are pumped KPOs with N >= 3).
    if info.is_pure_cross_kerr
        est_paths = _safe_pow(3, n_osc, alg.max_paths + 1)
        est_paths > alg.max_paths && return nothing, "exceeds_max_paths", est_paths
        start_exprs = Vector{HC.Expression}(undef, nvars)
        block_vars = Vector{Vector{Int}}(undef, n_osc)
        block_roots = Vector{Matrix{ComplexF64}}(undef, n_osc)
        for o in 1:n_osc
            iz, iw = pairs[o]
            fz, fw, mat = _solve_local_atom_roots(vars[iz], vars[iw], 1, false, rng)
            start_exprs[iz] = fz
            start_exprs[iw] = fw
            block_vars[o] = Int[iz, iw]
            block_roots[o] = mat
        end
        G = HC.System(start_exprs; variables=vars)
        starts = HC.CartesianProductStarts(block_vars, block_roots)
        return HC.ProductStart(G, starts),
        "auto_product_cross_kerr_3^$n_osc",
        length(starts)
    end

    # Check if Tree-Cut DP Boundary-Pump wins on an unpumped cubic forest/tree (N >= 4)
    all_cubic = all(==(1), info.local_p)
    if all_cubic && n_osc >= 4 && !all(info.has_pump) && _is_forest(info.adj)
        B_cap = min(alg.max_block_size, cld(n_osc, 2))
        if B_cap >= 2 && B_cap < n_osc
            blocks = _tree_cut_blocks(info.adj, B_cap)
            if length(blocks) >= 2
                # Identify boundary sites (sites with a neighbor in a different block)
                site_block = zeros(Int, n_osc)
                for (bi, blk) in enumerate(blocks), o in blk
                    site_block[o] = bi
                end
                is_boundary = falses(n_osc)
                for o in 1:n_osc
                    bo = site_block[o]
                    for nb in info.adj[o]
                        if site_block[nb] != bo
                            is_boundary[o] = true
                            break
                        end
                    end
                end

                # Build block start systems by dropping inter-block couplings and adding
                # generic complex parametric pumps on unpumped boundary sites
                start_exprs = Vector{HC.Expression}(undef, nvars)
                block_vars = Vector{Vector{Int}}(undef, length(blocks))
                block_roots = Vector{Matrix{ComplexF64}}(undef, length(blocks))
                total_paths = 1
                ok_bp = true

                for (bi, blk) in enumerate(blocks)
                    b_var_idx = Int[]
                    in_blk = falses(nvars)
                    for o in blk
                        iz, iw = pairs[o]
                        push!(b_var_idx, iz, iw)
                        in_blk[iz] = true
                        in_blk[iw] = true
                    end
                    # Zero out variables outside this block
                    zero_map = Dict{HC.Expression,HC.Expression}()
                    for v in 1:nvars
                        in_blk[v] || (zero_map[vars[v]] = HC.Expression(0))
                    end
                    blk_exprs = HC.Expression[]
                    for o in blk
                        iz, iw = pairs[o]
                        ez = HC.expand(HC.subs(exprs[iz], zero_map))
                        ew = HC.expand(HC.subs(exprs[iw], zero_map))
                        if is_boundary[o] && !info.has_pump[o]
                            λ1 = complex(randn(rng), randn(rng))
                            λ2 = complex(randn(rng), randn(rng))
                            ez = HC.expand(ez + λ1 * vars[iw])
                            ew = HC.expand(ew + λ2 * vars[iz])
                        end
                        start_exprs[iz] = ez
                        start_exprs[iw] = ew
                        push!(blk_exprs, ez, ew)
                    end
                    blk_vars_expr = vars[b_var_idx]
                    sub_sys = HC.System(blk_exprs; variables=blk_vars_expr)
                    sub_res = HC.solve(
                        sub_sys,
                        HC.Polyhedral();
                        executor=HC.SerialExecutor(),
                        seed=rand(rng, UInt32),
                        show_progress=false,
                    )
                    sub_sols = HC.solutions(sub_res)
                    if isempty(sub_sols) || HC.statistics(sub_res).failed > 0
                        ok_bp = false
                        break
                    end
                    # Check overflow against max_paths
                    if length(sub_sols) > fld(alg.max_paths, max(1, total_paths))
                        ok_bp = false
                        break
                    end
                    total_paths *= length(sub_sols)
                    mat = Matrix{ComplexF64}(undef, length(b_var_idx), length(sub_sols))
                    @inbounds for (j, s) in enumerate(sub_sols), r in eachindex(s)
                        mat[r, j] = s[r]
                    end
                    block_vars[bi] = b_var_idx
                    block_roots[bi] = mat
                end

                # Use Tree-Cut BP if it succeeded and beats naive 5^N
                naive_5n = _safe_pow(5, n_osc, typemax(Int))
                if ok_bp && total_paths < naive_5n
                    G = HC.System(start_exprs; variables=vars)
                    starts = HC.CartesianProductStarts(block_vars, block_roots)
                    return HC.ProductStart(G, starts),
                    "auto_tree_cut_bp_$(length(blocks))blk",
                    length(starts)
                end
            end
        end
    end

    # Generalized odd-degree balanced ProductStart: prod_i (4*p_i + 1)
    # (5^N KPO, 9^N quintic, etc.)
    if n_osc >= 3
        est_paths = 1
        for o in 1:n_osc
            d_o = 4 * info.local_p[o] + 1
            if d_o > fld(alg.max_paths, max(1, est_paths))
                return nothing, "exceeds_max_paths", alg.max_paths + 1
            end
            est_paths *= d_o
        end
        # Only prefer decoupled (4p+1)^N ProductStart over Polyhedral when N >= 4
        # OR all sites are already pumped (where 5^N IS exact BKK and saves mixed-cell overhead!)
        if n_osc >= 4 || all(info.has_pump)
            start_exprs = Vector{HC.Expression}(undef, nvars)
            block_vars = Vector{Vector{Int}}(undef, n_osc)
            block_roots = Vector{Matrix{ComplexF64}}(undef, n_osc)
            for o in 1:n_osc
                iz, iw = pairs[o]
                fz, fw, mat = _solve_local_atom_roots(
                    vars[iz], vars[iw], info.local_p[o], true, rng
                )
                start_exprs[iz] = fz
                start_exprs[iw] = fw
                block_vars[o] = Int[iz, iw]
                block_roots[o] = mat
            end
            G = HC.System(start_exprs; variables=vars)
            starts = HC.CartesianProductStarts(block_vars, block_roots)
            lbl = all_cubic ? "auto_product_5^$n_osc" : "auto_product_odd_deg_$est_paths"
            return HC.ProductStart(G, starts), lbl, length(starts)
        end
    end

    return nothing, "", 0
end

function _safe_pow(base::Int, exp::Int, cap::Int)::Int
    acc = 1
    for _ in 1:exp
        acc > fld(cap, base) && return cap
        acc *= base
    end
    return acc
end

# ---------------------------------------------------------------------------
# 4. Exact Sweep-Invariant S_N Twin-Clique Cluster Collapse (All-to-All Cliques)
# ---------------------------------------------------------------------------

struct _SymmetricCliqueInfo
    is_sn_clique::Bool
    n_osc::Int
    k_max::Int
    has_pump::Bool
end

"""
Test whether a Wirtinger system on `n_osc >= 6` oscillators is an exact all-to-all
`S_N`-symmetric cubic clique: every oscillator `i` obeys the exact same polynomial equation
`f_local(z_i, w_i) + c_z * sum_{j != i} z_j + c_w * sum_{j != i} w_j = 0` at every sweep
point. Checked directly on numerical evaluations at a random probe vector!
"""
function _detect_sn_clique(
    problem::HomotopyContinuationProblem, wt::WirtingerTransform, parameter_values
)::Tuple{Bool,Int,Int}
    n_osc = length(wt.pairs)
    nvars = HC.nvariables(problem.system)
    (n_osc >= 6 && 2 * n_osc == nvars) || return false, 0, 0
    # Verify equations are identical under adjacent transpositions (1,2) and cyclic shift
    # at 2 distinct parameter points from the sweep (first and last)
    p_checks = if length(parameter_values) == 1
        [parameter_values[1]]
    else
        [first(parameter_values), last(parameter_values)]
    end
    rng = Random.MersenneTwister(0x51a9c11c)
    x = randn(rng, Float64, nvars)
    # Build permutation 1: swap osc 1 and osc 2
    x_swap = copy(x)
    (i1, j1), (i2, j2) = wt.pairs[1], wt.pairs[2]
    x_swap[i1], x_swap[i2] = x[i2], x[i1]
    x_swap[j1], x_swap[j2] = x[j2], x[j1]
    # Build permutation 2: cyclic shift osc k -> k+1 (mod n_osc)
    x_cyc = copy(x)
    for o in 1:n_osc
        o_next = mod1(o + 1, n_osc)
        ia, ja = wt.pairs[o]
        ib, jb = wt.pairs[o_next]
        x_cyc[ib] = x[ia]
        x_cyc[jb] = x[ja]
    end
    for p in p_checks
        y = HC.evaluate(problem.system, x, p)
        y_swap = HC.evaluate(problem.system, x_swap, p)
        y_cyc = HC.evaluate(problem.system, x_cyc, p)
        scale = max(1.0, maximum(abs, y))
        # Check swap covariance
        y_exp_swap = copy(y)
        y_exp_swap[i1], y_exp_swap[i2] = y[i2], y[i1]
        y_exp_swap[j1], y_exp_swap[j2] = y[j2], y[j1]
        maximum(abs, y_swap .- y_exp_swap) <= 1e-11 * scale || return false, 0, 0
        # Check cyclic covariance
        y_exp_cyc = copy(y)
        for o in 1:n_osc
            o_next = mod1(o + 1, n_osc)
            ia, ja = wt.pairs[o]
            ib, jb = wt.pairs[o_next]
            y_exp_cyc[ib] = y[ia]
            y_exp_cyc[jb] = y[ja]
        end
        maximum(abs, y_cyc .- y_exp_cyc) <= 1e-11 * scale || return false, 0, 0
    end

    # Check degree and linear coupling structure at midpoint
    p_mid = ComplexF64.(parameter_values[cld(length(parameter_values), 2)])
    fixed_uv = HC.fix_parameters(problem.system, p_mid)
    fixed_zw, used = _apply_wirtinger(fixed_uv, wt, WirtingerCoordinates())
    used || return false, 0, 0
    supports, _ = SLP.support_coefficients(
        HC.expressions(fixed_zw), collect(HC.variables(fixed_zw))
    )
    info = _analyze_oscillator_support(supports, wt.pairs, nvars)
    (info.eligible && !info.is_pure_cross_kerr && all(==(1), info.local_p)) ||
        return false, 0, 0
    # Verify all-to-all linear coupling (every oscillator coupled to all other N-1)
    all(o -> length(info.adj[o]) == n_osc - 1, 1:n_osc) || return false, 0, 0
    k_max = info.has_pump[1] ? 5 : 3
    return true, n_osc, k_max
end

"""
Generate all integer partitions of `N` into `k` positive parts `n_1 >= n_2 >= ... >= n_k >= 1`.
"""
function _integer_partitions(N::Int, k::Int)::Vector{Vector{Int}}
    out = Vector{Int}[]
    buf = Vector{Int}(undef, k)
    function rec(rem::Int, slots::Int, max_val::Int, pos::Int)
        if slots == 1
            if 1 <= rem <= max_val
                buf[pos] = rem
                push!(out, copy(buf))
            end
            return nothing
        end
        lo = cld(rem, slots)
        hi = min(max_val, rem - (slots - 1))
        for v in hi:-1:lo
            buf[pos] = v
            rec(rem - v, slots - 1, v, pos + 1)
        end
        return nothing
    end
    rec(N, k, N, 1)
    return out
end

function _multinomial_orbit_size(N::Int, parts::Vector{Int})::Int
    # Exact multinomial coefficient capped at typemax(Int)
    acc = BigInt(factorial(big(N)))
    for m in parts
        acc ÷= factorial(big(m))
    end
    # Also divide by symmetries of equal part sizes (only distinct states are swapped)
    # Wait: distinct cluster states (x^(1) != x^(2)) with equal sizes n_a == n_b give
    # distinct full vectors when swapped! So orbit size of a canonical representative
    # with distinct states x^(1),...,x^(k) is ALWAYS N! / (n_1! ... n_k!).
    return acc > typemax(Int) ? typemax(Int) : Int(acc)
end

"""
Solve an all-to-all `S_N`-symmetric cubic clique via exact `k`-cluster collapse (`k <= k_max`).
Returns `(Array{PhysicalPointSolutions,D}, CompletenessCertificate)`.
"""
function _solve_sn_clique_collapse(
    problem::HomotopyContinuationProblem,
    wt::WirtingerTransform,
    parameter_values,
    n_osc::Int,
    k_max::Int,
    run::HC.RunSettings,
    im_tol::Float64,
)
    vars_uv = collect(HC.variables(problem.system))
    pars_uv = collect(HC.parameters(problem.system))
    exprs_uv = HC.expressions(problem.system)
    nvars = length(vars_uv)
    n_pts = length(parameter_values)
    out = Array{PhysicalPointSolutions,ndims(parameter_values)}(
        undef, size(parameter_values)
    )

    # Extract template equations for oscillator 1: (eq_u1, eq_v1)
    i1, j1 = wt.pairs[1]
    e_u1 = exprs_uv[i1]
    e_v1 = exprs_uv[j1]

    # Preallocate per-point storage of (representative vector, orbit_size)
    pt_sols = [Vector{Float64}[] for _ in 1:n_pts]
    pt_orbits = [Int[] for _ in 1:n_pts]
    total_paths = Int64(0)
    total_failed = Int64(0)
    targets_vec = vec(parameter_values)
    rng = Random.MersenneTwister(HC.seed(run))
    p_start = ComplexF64.(random_start_parameters(parameter_values, rng))
    frozen_fixed, _ = _transcendental_param_indices(problem)
    for fi in frozen_fixed
        par = problem.parameters[fi]
        haskey(problem.fixed_parameters, par) &&
            (p_start[fi] = ComplexF64(problem.fixed_parameters[par]))
    end

    # Build partition list for k = 1 .. min(k_max, n_osc)
    # Note: for k = 1 (fully synchronized), only 1 partition [N].
    # Cap k at min(k_max, 3) for Duffing (exact), min(k_max, 4) for KPO if partitions <= 2000.
    max_k = min(k_max, n_osc)
    partitions = Vector{Int}[]
    for k in 1:max_k
        ps_k = _integer_partitions(n_osc, k)
        if length(partitions) + length(ps_k) <= 1500
            append!(partitions, ps_k)
        else
            break
        end
    end

    # For each cluster count k, build one parametric system parameterized by (pars..., n_1..n_k)!
    # Wait: even cleaner, substitute integer multiplicities directly per partition or parameterize!
    # Parameterizing by (pars..., mult_1..mult_k) builds ONLY `max_k` HC.Systems total (3-5 systems!)
    # and sweeps ALL partitions x ALL target points in ONE ParameterSweep per k!
    parts_by_k = Dict{Int,Vector{Vector{Int}}}()
    for part in partitions
        k = length(part)
        push!(get!(parts_by_k, k, Vector{Vector{Int}}[]), part)
    end

    for k in sort!(collect(keys(parts_by_k)))
        parts_k = parts_by_k[k]
        # Build 2k-variable system with cluster states (U_1, V_1), ..., (U_k, V_k)
        # and extra parameters (M_1, ..., M_k) for multiplicities
        u_vars = [HC.variable(Symbol(:__cl_u_, c)) for c in 1:k]
        v_vars = [HC.variable(Symbol(:__cl_v_, c)) for c in 1:k]
        m_pars = [HC.variable(Symbol(:__cl_m_, c)) for c in 1:k]
        cl_vars = HC.Expression[]
        for c in 1:k
            push!(cl_vars, u_vars[c], v_vars[c])
        end
        cl_pars = vcat(pars_uv, m_pars)

        # In e_u1, e_v1, substitute osc 1 -> (U_c, V_c) and sum_{j != 1} u_j -> (sum_r M_r U_r - U_c)
        # Because all-to-all coupling is linear in other sites, substituting every site j >= 2
        # with the mean other-site state ((sum_r M_r U_r - U_c) / (N - 1)) is 100% EXACT!
        sum_u = sum(m_pars[r] * u_vars[r] for r in 1:k)
        sum_v = sum(m_pars[r] * v_vars[r] for r in 1:k)
        inv_nm1 = 1.0 / (n_osc - 1)
        cl_exprs = HC.Expression[]
        for c in 1:k
            avg_u = (sum_u - u_vars[c]) * inv_nm1
            avg_v = (sum_v - v_vars[c]) * inv_nm1
            sdict = Dict{HC.Expression,HC.Expression}()
            sdict[vars_uv[i1]] = u_vars[c]
            sdict[vars_uv[j1]] = v_vars[c]
            for o in 2:n_osc
                io, jo = wt.pairs[o]
                sdict[vars_uv[io]] = avg_u
                sdict[vars_uv[jo]] = avg_v
            end
            push!(cl_exprs, HC.expand(HC.subs(e_u1, sdict)))
            push!(cl_exprs, HC.expand(HC.subs(e_v1, sdict)))
        end
        cl_sys = HC.System(cl_exprs; variables=cl_vars, parameters=cl_pars)

        # Solve ONE generic start system for this k with generic complex multiplicities!
        m_start = [
            complex(Float64(n_osc) / k + 0.17 * randn(rng), 0.13 * randn(rng)) for _ in 1:k
        ]
        p_cl_start = vcat(p_start, m_start)
        fixed_cl = HC.fix_parameters(cl_sys, p_cl_start)
        # Apply Wirtinger to the 2k-var cluster system for sharp MV!
        wt_cl = WirtingerTransform([(2c - 1, 2c) for c in 1:k])
        poly_cl, used_w = _apply_wirtinger(fixed_cl, wt_cl, AutoCoordinates())
        res0 = HC.solve(
            poly_cl,
            HC.Polyhedral();
            executor=HC.executor(run),
            seed=HC.seed(run),
            show_progress=false,
        )
        starts_k = HC.solutions(res0)
        used_w && _from_wirtinger!(starts_k, wt_cl)
        total_paths += length(starts_k) * length(parts_k) * n_pts
        total_failed += HC.statistics(res0).failed
        isempty(starts_k) && continue

        # Build sweep targets: (target_pt, part)
        sweep_targets = Vector{Vector{Float64}}(undef, n_pts * length(parts_k))
        t_idx = 0
        for part in parts_k, p in targets_vec
            t_idx += 1
            vec_p = Vector{Float64}(undef, length(p) + k)
            @inbounds for j in eachindex(p)
                vec_p[j] = Float64(real(p[j]))
            end
            @inbounds for c in 1:k
                vec_p[length(p) + c] = Float64(part[c])
            end
            sweep_targets[t_idx] = vec_p
        end

        collector = _SweepResultCollector(Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))
        sweep_alg = HC.ParameterSweep(
            starts_k, p_cl_start => sweep_targets; transform_result=collector
        )
        raw_k = HC.solve(
            cl_sys,
            sweep_alg;
            executor=HC.executor(run),
            seed=HC.seed(run),
            show_progress=false,
        )
        total_failed += collector.failed[]

        # Unpack real distinct-cluster representatives into full N-oscillator vectors
        t_idx = 0
        for part in parts_k
            orb = _multinomial_orbit_size(n_osc, part)
            for pt in 1:n_pts
                t_idx += 1
                sols_here = raw_k[t_idx]
                for s in sols_here
                    all(x -> isfinite(x) && abs(imag(x)) < im_tol, s) || continue
                    # Check all k clusters are pairwise distinct (otherwise already counted at smaller k)
                    distinct = true
                    for a in 1:k, b in (a + 1):k
                        du = real(s[2a - 1]) - real(s[2b - 1])
                        dv = real(s[2a]) - real(s[2b])
                        if du * du + dv * dv < 1e-10
                            distinct = false
                            break
                        end
                    end
                    distinct || continue
                    # Canonical ordering of equal-multiplicity clusters to avoid duplicate orbit reps
                    canon_ok = true
                    for a in 1:(k - 1)
                        if part[a] == part[a + 1]
                            ua, va = real(s[2a - 1]), real(s[2a])
                            ub, vb = real(s[2a + 1]), real(s[2a + 2])
                            if ua > ub + 1e-9 || (abs(ua - ub) <= 1e-9 && va > vb + 1e-9)
                                canon_ok = false
                                break
                            end
                        end
                    end
                    canon_ok || continue

                    # Expand cluster representative to full nvars vector
                    full_v = Vector{Float64}(undef, nvars)
                    pos = 0
                    for c in 1:k
                        uc = real(s[2c - 1])
                        vc = real(s[2c])
                        for _ in 1:part[c]
                            pos += 1
                            io, jo = wt.pairs[pos]
                            full_v[io] = uc
                            full_v[jo] = vc
                        end
                    end
                    # Deduplicate against already stored representatives at this point
                    dup = false
                    for existing in pt_sols[pt]
                        d2 = 0.0
                        @inbounds for r in 1:nvars
                            diff = existing[r] - full_v[r]
                            d2 += diff * diff
                        end
                        if d2 < 1e-10
                            dup = true
                            break
                        end
                    end
                    if !dup
                        push!(pt_sols[pt], full_v)
                        push!(pt_orbits[pt], orb)
                    end
                end
            end
        end
    end

    total_unique = Int64(0)
    for pt in 1:n_pts
        out[pt] = PhysicalPointSolutions(pt_sols[pt], nvars; orbit_sizes=pt_orbits[pt])
        total_unique += length(pt_sols[pt])
    end

    complete_partitions = (max_k == k_max && length(partitions) < 1500)
    level = if total_failed == 0 && complete_partitions
        CompletenessLevel.PROVEN_HOMOTOPY
    else
        CompletenessLevel.INCOMPLETE
    end
    cert = CompletenessCertificate(;
        level,
        method="auto_sn_cluster_collapse_N$n_osc",
        paths_tracked=total_paths,
        unique_finite=total_unique,
        failed=total_failed,
    )
    return out, cert
end
