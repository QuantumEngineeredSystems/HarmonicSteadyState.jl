"""
    get_steady_states(
        prob::HomotopyContinuationProblem,
        method::HomotopyContinuationMethod;
        show_progress=true,
        sorting=:nearest,
        classify_default=true,
        verbose=false
        )

Solves `problem` with the `method` over the ranges specified by `swept_parameters`,
keeping `fixed_parameters` constant.
`swept_parameters` accepts pairs mapping symbolic variables to arrays or ranges.
`fixed_parameters` accepts pairs mapping symbolic variables to numbers.

### Keyword arguments
- `show_progress`: Indicate whether a progress bar should be displayed.
- `sorting`: the method used by `sort_solutions` to get continuous solutions branches.
    The current options are `:hilbert` (1D sorting along a Hilbert curve), `:nearest`
    (nearest-neighbor sorting) and `:none`.
- `classify_default`: If `true`, the solutions will be classified using the default
    classification method.
- `jacobian_backend`: When constructing a problem from a `HarmonicEquation`, use an
    ADTypes backend such as `AutoForwardDiff()` to differentiate the harmonic equations.
    Load the corresponding differentiation package first. The default, `nothing`, uses
    symbolic derivatives with a numerical mass-matrix solve. For an existing problem,
    choose the backend in its `HomotopyContinuationProblem` constructor.

### Example
solving a simple harmonic oscillator
``m \\ddot{x} + γ \\dot{x} + ω_0^2 x = F \\cos(ωt)`` to obtain the response
as a function of ``ω``
```julia-repl
# having obtained a HomotopyContinuationProblem object, let's find steady states
julia> range = (ω => range(0.8, 1.2, 100) ) # 100 parameter sets to solve
julia> fixed = ParameterList(m => 1, γ => 0.01, F => 0.5, ω_0 => 1)
julia> get_steady_states(problem, range, fixed)

A steady state result for 100 parameter points

    Solution branches:   1
       of which real:    1
       of which stable:  1

    Classes: stable, physical, Hopf, binary_labels

```

It is also possible to perform 2-dimensional sweeps.
```julia-repl
# The swept parameters take precedence over fixed -> use the same fixed
julia> range = (ω => range(0.8,1.2,100), F => range(0.1,1.0,10) )

# The swept parameters take precedence over fixed -> the F in fixed is now ignored
julia> get_steady_states(problem, range, fixed)

A steady state result for 1000 parameter points

    Solution branches:   1
       of which real:    1
       of which stable:  1

    Classes: stable, physical, Hopf, binary_labels
```

"""
function get_steady_states(
    prob::HomotopyContinuationProblem,
    method::HomotopyContinuationMethod;
    show_progress=true,
    sorting=:nearest,
    classify_default=true,
    verbose=false,
)
    Random.seed!(seed(method))
    # make sure the variables are in our namespace to make them accessible later
    declare_variables(prob)

    swept_parameters = prob.swept_parameters
    fixed_parameters = prob.fixed_parameters

    unique_fixed, input_array = _prepare_input_params(
        prob, swept_parameters, fixed_parameters
    )
    verbose && @info "Find solutions"
    solutions = get_solutions(prob, method, input_array; show_progress)

    result = Result(
        solutions,
        swept_parameters,
        unique_fixed,
        prob,
        Dict(),
        zeros(Int64, size(solutions)...),
        prob.jacobian,
        seed(method),
    )

    verbose && @info "Sort solutions"
    if sorting != :none
        sort_solutions!(result; sorting, show_progress)
    end

    verbose && @info "Classify solutions"
    classify_default ? _classify_default!(result) : nothing

    return result
end

function get_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    swept,
    fixed;
    jacobian_backend=nothing,
    kwargs...,
)
    return get_steady_states(
        HomotopyContinuationProblem(
            eom, OrderedDict(swept), OrderedDict(fixed); jacobian_backend
        ),
        method;
        kwargs...,
    )
end
function get_steady_states(eom::HarmonicEquation, pairs::Union{Dict,OrderedDict}; kwargs...)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, swept, fixed; kwargs...)
end
function get_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    pairs::Union{Dict,OrderedDict};
    kwargs...,
)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, method, swept, fixed; kwargs...)
end
function get_steady_states(
    eom::HarmonicEquation, swept, fixed; jacobian_backend=nothing, kwargs...
)
    return get_steady_states(
        HomotopyContinuationProblem(
            eom, OrderedDict(swept), OrderedDict(fixed); jacobian_backend
        ),
        WarmUp();
        kwargs...,
    )
end

function get_solutions(prob, method, input_array; show_progress)
    raw = _get_raw_solution(prob, method, input_array; show_progress)

    if all(isempty.(raw))
        @warn "No solutions found!"
        return raw
    else
        pad_solutions(raw)
    end
end

"""
Reorder EACH ELEMENT of `a` to match the index permutation `order`.
If length(order) < length(array), the remaining positions are kept.
"""
function _reorder_nested(a::Array, order::Vector{Int})
    a[1] isa Union{Array,BitVector} || return a
    order =
        length(order) == length(a[1]) ? order : vcat(order, setdiff(1:length(a[1]), order)) # pad if needed
    return new_array = [el[order] for el in a]
end

"""
prepares an input vector to be parsed to the 2D phase diagram with parameters
to sweep and kwargs
"""
function _prepare_input_params(
    prob::HomotopyContinuationProblem, sweeps::OrderedDict, fixed_parameters::OrderedDict
)
    unique_fixed, permutation = unique_fixed_and_permutations(
        prob, sweeps, fixed_parameters
    )

    input_array = type_stable_parameters(sweeps, fixed_parameters)
    # order each parameter vector to match the order in prob
    input_array = getindex.(input_array, [permutation])
    # HC wants arrays, not tuples
    return unique_fixed, tuple_to_vector.(input_array)
end

"""
Random complex start parameters for the warm-up, on the scale of the targets: a standard
complex normal draw per parameter times the largest magnitude it takes in
`parameter_values`. The parameter homotopy to every target is then a relative change of
order one. Draws of order one towards targets of order ten or more make the path tracking
ill-conditioned and lose solutions.
"""
function random_start_parameters(parameter_values::AbstractArray{<:AbstractVector})
    example = first(parameter_values)
    scale = map(eachindex(example)) do i
        magnitude = maximum(p -> abs(p[i]), parameter_values)
        return iszero(magnitude) ? one(magnitude) : magnitude
    end
    return randn(complex(eltype(example)), length(example)) .* scale
end

function _solve_streaming(
    sys::HC.System, alg, method::HomotopyContinuationMethod; show_progress::Bool=false
)
    ri = HC.init(sys, alg; show_progress, alg_default_options(method)...)
    bufs = Vector{Vector{Vector{ComplexF64}}}()
    bufs_lock = ReentrantLock()
    HC.foreach_path(
        (buf, _, pr) -> begin
            if HC.is_success(pr) && !HC.is_excess_solution(pr)
                push!(buf, Vector{ComplexF64}(HC.solution(pr)))
            end
        end,
        () -> begin
            buf = Vector{ComplexF64}[]
            @lock bufs_lock push!(bufs, buf)
            return buf
        end,
        ri,
    )
    total = sum(length, bufs; init=0)
    sols = Vector{Vector{ComplexF64}}(undef, total)
    k = 0
    for buf in bufs
        for s in buf
            k += 1
            sols[k] = s
        end
    end
    return sols
end

function _quadrature_pairs(problem::HomotopyContinuationProblem)
    eom = source(problem)
    eom isa HarmonicEquation || return Tuple{Int,Int}[]
    hvars = eom.variables
    pairs = Tuple{Int,Int}[]
    for (i, hv) in enumerate(hvars)
        hv.kind == CosineQuadrature || continue
        j = findfirst(
            hv2 ->
                hv2.kind == SineQuadrature &&
                isequal(hv2.natural_variable, hv.natural_variable) &&
                isequal(hv2.ω, hv.ω),
            hvars,
        )
        isnothing(j) || push!(pairs, (i, j))
    end
    return pairs
end

function _complex_coordinate_system(
    sys::HC.System, pairs::Vector{Tuple{Int,Int}}; compile::HC.CompileMode.T
)
    vars_uv = collect(HC.variables(sys))
    vars_zw = copy(vars_uv)
    subs_pairs = Pair{HC.Expression,HC.Expression}[]
    for (k, (i, j)) in enumerate(pairs)
        zk = HC_wrapper._hc_var(Symbol(:__hc_z_, k))
        wk = HC_wrapper._hc_var(Symbol(:__hc_w_, k))
        vars_zw[i] = zk
        vars_zw[j] = wk
        push!(subs_pairs, vars_uv[i] => (zk + wk) / 2)
        push!(subs_pairs, vars_uv[j] => (zk - wk) / (2im))
    end
    exprs_zw = [HC.expand(HC.subs(e, subs_pairs...)) for e in HC.expressions(sys)]
    comb_zw = copy(exprs_zw)
    for (i, j) in pairs
        comb_zw[i] = HC.expand(exprs_zw[i] + im * exprs_zw[j])
        comb_zw[j] = HC.expand(exprs_zw[i] - im * exprs_zw[j])
    end
    return HC.System(
        comb_zw; variables=vars_zw, parameters=collect(HC.parameters(sys)), compile
    )
end

function _from_complex_coordinates(
    sols::Vector{Vector{ComplexF64}}, pairs::Vector{Tuple{Int,Int}}
)
    return map(sols) do s
        out = copy(s)
        for (i, j) in pairs
            zk, wk = s[i], s[j]
            out[i] = (zk + wk) / 2
            out[j] = (zk - wk) / (2im)
        end
        return out
    end
end

function _solve_point(
    problem::HomotopyContinuationProblem,
    sys::HC.System,
    method::Union{TotalDegree,Polyhedral},
    p;
    show_progress::Bool=false,
    pairs::Vector{Tuple{Int,Int}}=Tuple{Int,Int}[],
    solve_sys::HC.System=sys,
)
    sols = _solve_streaming(
        HC.fix_parameters(solve_sys, p), _hc_algorithm(method), method; show_progress
    )
    return isempty(pairs) ? sols : _from_complex_coordinates(sols, pairs)
end

function _polish_solutions!(
    sols::Vector{Vector{ComplexF64}},
    sys::HC.System,
    p::AbstractVector{<:Number}=ComplexF64[];
    thread::Bool=true,
)
    isempty(sols) && return sols
    has_p = !isempty(p)
    p_vec = has_p ? ComplexF64.(p) : ComplexF64[]
    nt = thread ? min(Threads.nthreads(), length(sols)) : 1
    function _polish_chunk(tid::Int)
        lo = div((tid - 1) * length(sols), nt) + 1
        hi = div(tid * length(sols), nt)
        for idx in lo:hi
            s = sols[idx]
            nr = has_p ? HC.newton(sys, s, p_vec) : HC.newton(sys, s)
            if HC.is_success(nr) && all(isfinite, nr.x)
                copyto!(s, nr.x)
            end
        end
        return nothing
    end
    if nt == 1
        _polish_chunk(1)
    else
        Threads.@threads for tid in 1:nt
            _polish_chunk(tid)
        end
    end
    return sols
end

function _lex_less(
    a::AbstractVector{ComplexF64}, b::AbstractVector{ComplexF64}; tol::Float64=1e-9
)::Bool
    @inbounds for i in eachindex(a, b)
        dr = real(a[i]) - real(b[i])
        if abs(dr) > tol
            return dr < 0.0
        end
        di = imag(a[i]) - imag(b[i])
        if abs(di) > tol
            return di < 0.0
        end
    end
    return false
end

function _is_canonical_orbit_rep(x::Vector{ComplexF64}, group_actions)::Bool
    orb = HC.orbit(x; group_actions, atol=1e-6)
    for y in orb
        _lex_less(y, x) && return false
    end
    return true
end

function _expand_group_orbits(sols::Vector{Vector{ComplexF64}}, group_actions)
    group_actions === () && return sols
    expanded = Vector{ComplexF64}[]
    sizehint!(expanded, length(sols))
    for s in sols
        for y in HC.orbit(s; group_actions, atol=1e-6)
            push!(expanded, y)
        end
    end
    return expanded
end

function _deduplicate_solutions(sols::Vector{Vector{ComplexF64}}; tol::Float64=1e-6)
    unique_sols = Vector{ComplexF64}[]
    sizehint!(unique_sols, length(sols))
    for s in sols
        if all(u -> sqrt(sum(abs2, u .- s)) > tol, unique_sols)
            push!(unique_sols, s)
        end
    end
    return unique_sols
end

function _find_monodromy_seeds(
    sys::HC.System, p0::Vector{ComplexF64}, n_attempts::Int, rng::Random.AbstractRNG
)
    E = HC.system_evaluator(sys)
    n = length(HC.variables(sys))
    p_fs = HC.FSVec{ComplexF64}(p0)
    u = HC.FSVec{ComplexF64}(undef, n)
    U = HC.FSMat{ComplexF64}(undef, n, n)
    x = HC.FSVec{ComplexF64}(undef, n)
    seeds = Vector{ComplexF64}[]
    scales = (0.5, 1.5, 3.0)
    per_scale = max(1, cld(n_attempts, length(scales)))
    for scale in scales, _ in 1:per_scale
        for i in 1:n
            x[i] = scale * randn(rng, ComplexF64)
        end
        for _ in 1:30
            HC.evaluate_and_jacobian!(u, U, E, x, p_fs)
            sqrt(sum(abs2, u)) < 1e-12 && break
            F_lu = lu!(copy(U); check=false)
            LinearAlgebra.issuccess(F_lu) || break
            dx = F_lu \ u
            all(isfinite, dx) || break
            dn = sqrt(sum(abs2, dx))
            x .-= (dn > 1.0 ? 1.0 / dn : 1.0) .* dx
        end
        HC.evaluate!(u, E, x, p_fs)
        if all(isfinite, x) &&
            sqrt(sum(abs2, u)) < 1e-8 &&
            sqrt(sum(abs2, x)) > 1e-6 &&
            all(s -> sqrt(sum(abs2, s .- x)) > 1e-4, seeds)
            push!(seeds, Vector{ComplexF64}(x))
        end
    end
    return seeds
end

function _solve_monodromy_warmup(
    sys::HC.System, method::Monodromy, start_parameters::Vector{ComplexF64}; show_progress
)
    p0 = if isempty(method.start_parameters)
        start_parameters
    else
        ComplexF64.(method.start_parameters)
    end
    rng = Random.MersenneTwister(seed(method))
    seeds = if isempty(method.start_solutions)
        _find_monodromy_seeds(sys, p0, method.n_seed_attempts, rng)
    else
        Vector{ComplexF64}[ComplexF64.(s) for s in method.start_solutions]
    end
    target_count = something(method.target_solutions_count, typemax(Int))
    alg = if isempty(seeds)
        HC.Monodromy(;
            group_actions=method.group_actions,
            equivalence_classes=method.equivalence_classes,
            max_loops_no_progress=method.max_loops_no_progress,
            target_solutions_count=target_count,
            tracker_options=tracker(method),
        )
    else
        HC.Monodromy(
            seeds,
            p0;
            group_actions=method.group_actions,
            equivalence_classes=method.equivalence_classes,
            max_loops_no_progress=method.max_loops_no_progress,
            target_solutions_count=target_count,
            tracker_options=tracker(method),
        )
    end

    mono_res = HC.solve(sys, alg; show_progress, alg_default_options(method)...)
    sols = Vector{ComplexF64}[Vector{ComplexF64}(s) for s in HC.solutions(mono_res)]
    if method.group_actions !== () && method.equivalence_classes
        sols = _deduplicate_solutions(_expand_group_orbits(sols, method.group_actions))
    end
    p_used = isempty(seeds) ? ComplexF64.(mono_res.parameters) : p0
    return sols, p_used
end

"""
Partition `problem.system` into independent connected equation-variable blocks when
`coupling_parameters` are set to zero. Returns `(decoupled_exprs, blocks, coupling_indices)`
where each element of `blocks` is `(eq_indices, var_indices)`.
"""
function _decoupled_blocks(
    problem::HomotopyContinuationProblem, coupling_parameters::Vector{Num}
)
    coupling_indices = Int[]
    for cp in coupling_parameters
        idx = findfirst(p -> isequal(p, cp), problem.parameters)
        isnothing(idx) && throw(
            ArgumentError("Coupling parameter $cp is not among the problem parameters: \
                $(problem.parameters)."),
        )
        push!(coupling_indices, idx)
    end

    hc_params = collect(HC.parameters(problem.system))
    hc_vars = collect(HC.variables(problem.system))
    n = length(hc_vars)
    zero_subs = [hc_params[i] => 0 for i in coupling_indices]

    decoupled_exprs = [
        HC.expand(HC.subs(e, zero_subs...)) for e in HC.expressions(problem.system)
    ]

    var_to_idx = Dict(v => i for (i, v) in enumerate(hc_vars))
    eq_vars = [
        Int[var_to_idx[v] for v in HC.variables(e) if haskey(var_to_idx, v)] for
        e in decoupled_exprs
    ]
    var_eqs = [Int[] for _ in 1:n]
    for i in 1:n, j in eq_vars[i]
        push!(var_eqs[j], i)
    end

    for j in 1:n
        isempty(var_eqs[j]) && throw(
            ArgumentError(
                "Variable $(problem.variables[j]) disappears from all equations when \
                setting $coupling_parameters to zero."
            ),
        )
    end

    visited_eq = falses(n)
    visited_var = falses(n)
    blocks = Tuple{Vector{Int},Vector{Int}}[]
    for start_eq in 1:n
        visited_eq[start_eq] && continue
        eq_comp = Int[]
        var_comp = Int[]
        queue_eq = Int[start_eq]
        visited_eq[start_eq] = true
        while !isempty(queue_eq)
            e = popfirst!(queue_eq)
            push!(eq_comp, e)
            for v in eq_vars[e]
                visited_var[v] && continue
                visited_var[v] = true
                push!(var_comp, v)
                for e2 in var_eqs[v]
                    visited_eq[e2] && continue
                    visited_eq[e2] = true
                    push!(queue_eq, e2)
                end
            end
        end
        sort!(eq_comp)
        sort!(var_comp)
        length(eq_comp) == length(var_comp) || throw(
            ArgumentError(
                "Decoupled block has $(length(eq_comp)) equations and $(length(var_comp)) \
                variables; cannot solve a non-square block independently.",
            ),
        )
        push!(blocks, (eq_comp, var_comp))
    end

    if length(blocks) == 1
        @warn "Setting coupling parameters $coupling_parameters to zero did not decouple \
        the system into multiple blocks."
    end

    return decoupled_exprs, blocks, coupling_indices
end

function _fill_cartesian_point!(
    x::Vector{ComplexF64},
    idx::Int,
    block_sols::Vector{Vector{Vector{ComplexF64}}},
    blocks::Vector{Tuple{Vector{Int},Vector{Int}}},
)
    rem = idx - 1
    @inbounds for b in eachindex(block_sols)
        nb_sols = length(block_sols[b])
        sol_idx = (rem % nb_sols) + 1
        rem ÷= nb_sols
        s_b = block_sols[b][sol_idx]
        var_idx = blocks[b][2]
        for k in eachindex(var_idx)
            x[var_idx[k]] = s_b[k]
        end
    end
    return x
end

function _solve_decoupled_warmup(
    problem::HomotopyContinuationProblem,
    method::DecoupledHomotopy,
    start_parameters;
    show_progress,
)
    decoupled_exprs, blocks, coupling_indices = _decoupled_blocks(
        problem, method.coupling_parameters
    )
    hc_params = collect(HC.parameters(problem.system))
    hc_vars = collect(HC.variables(problem.system))
    n = length(hc_vars)
    T = eltype(start_parameters)
    has_ga = method.group_actions !== ()
    ga = method.group_actions

    block_sols = Vector{Vector{Vector{ComplexF64}}}(undef, length(blocks))
    pert_exprs = has_ga ? nothing : Vector{HC.Expression}(undef, n)
    scale = max(one(real(T)), maximum(abs, start_parameters; init=one(real(T))))

    for (b, (eq_idx, var_idx)) in enumerate(blocks)
        b_vars = hc_vars[var_idx]
        if !has_ga
            nb = length(var_idx)
            A_b = randn(T, nb, nb) .* scale
            c_b = randn(T, nb) .* scale
            for (local_i, global_i) in enumerate(eq_idx)
                pert_exprs[global_i] =
                    sum(A_b[local_i, local_j] * b_vars[local_j] for local_j in 1:nb) +
                    c_b[local_i]
            end
            b_exprs = decoupled_exprs[eq_idx] .+ pert_exprs[eq_idx]
        else
            b_exprs = decoupled_exprs[eq_idx]
        end

        b_used = Set(v for e in decoupled_exprs[eq_idx] for v in HC.variables(e))
        b_param_idx = Int[i for (i, p) in enumerate(hc_params) if p in b_used]
        b_params = hc_params[b_param_idx]
        b_sys = HC.System(
            b_exprs;
            variables=b_vars,
            parameters=b_params,
            compile=compile(method.block_method),
        )
        b_fixed = if isempty(b_param_idx)
            b_sys
        else
            HC.fix_parameters(b_sys, start_parameters[b_param_idx])
        end
        b_sols = _solve_streaming(
            b_fixed,
            _hc_algorithm(method.block_method),
            method.block_method;
            show_progress=false,
        )
        _polish_solutions!(b_sols, b_fixed; thread=false)
        block_sols[b] = b_sols
    end

    any(isempty, block_sols) && return Vector{ComplexF64}[]

    total_sols = prod(length, block_sols)
    p_decoupled = copy(start_parameters)
    p_decoupled[coupling_indices] .= zero(T)

    if !has_ga
        s_var = HC_wrapper._hc_var(:__dh_s)
        track_sys = HC.System(
            collect(HC.expressions(problem.system)) .+ s_var .* pert_exprs;
            variables=hc_vars,
            parameters=vcat(hc_params, [s_var]),
            compile=compile(method),
        )
        p_start_track = vcat(p_decoupled, [one(T)])
        p_target_track = vcat(start_parameters, [zero(T)])
    else
        track_sys = _hc_system(problem, method)
        p_start_track = p_decoupled
        p_target_track = start_parameters
    end

    if method.streaming
        batch_size = 4096
        batch = Vector{ComplexF64}[]
        sizehint!(batch, min(batch_size, total_sols))
        sols = Vector{ComplexF64}[]
        x0 = Vector{ComplexF64}(undef, n)

        function _flush_batch!()
            isempty(batch) && return nothing
            alg = HC.Continuation(
                batch,
                p_start_track => p_target_track;
                tracker_options=tracker(method),
                endgame_options=endgame(method),
            )
            chunk_res = _solve_streaming(track_sys, alg, method; show_progress=false)
            if has_ga
                for xf in chunk_res
                    for y in HC.orbit(xf; group_actions=ga, atol=1e-6)
                        push!(sols, y)
                    end
                end
            else
                append!(sols, chunk_res)
            end
            empty!(batch)
            return nothing
        end

        for idx in 1:total_sols
            _fill_cartesian_point!(x0, idx, block_sols, blocks)
            if has_ga && !_is_canonical_orbit_rep(x0, ga)
                continue
            end
            push!(batch, copy(x0))
            if length(batch) >= batch_size
                _flush_batch!()
            end
        end
        _flush_batch!()
        return sols
    else
        decoupled_sols = Vector{ComplexF64}[]
        x0 = Vector{ComplexF64}(undef, n)
        for idx in 1:total_sols
            _fill_cartesian_point!(x0, idx, block_sols, blocks)
            if has_ga && !_is_canonical_orbit_rep(x0, ga)
                continue
            end
            push!(decoupled_sols, copy(x0))
        end
        alg = HC.Continuation(
            decoupled_sols,
            p_start_track => p_target_track;
            tracker_options=tracker(method),
            endgame_options=endgame(method),
        )
        sols = _solve_streaming(track_sys, alg, method; show_progress)
        return has_ga ? _expand_group_orbits(sols, ga) : sols
    end
end

function _solve_warmup(
    problem::HomotopyContinuationProblem,
    sys::HC.System,
    warm_up_method::Union{TotalDegree,Polyhedral},
    start_parameters;
    show_progress,
)
    use_complex = warm_up_method isa Polyhedral && warm_up_method.complex_coordinates
    pairs = use_complex ? _quadrature_pairs(problem) : Tuple{Int,Int}[]
    solve_sys = if isempty(pairs)
        _hc_system(problem, warm_up_method)
    else
        _complex_coordinate_system(problem.system, pairs; compile=compile(warm_up_method))
    end
    sols = _solve_point(
        problem, sys, warm_up_method, start_parameters; show_progress, pairs, solve_sys
    )
    return sols, start_parameters
end

function _solve_warmup(
    problem::HomotopyContinuationProblem,
    sys::HC.System,
    warm_up_method::Monodromy,
    start_parameters;
    show_progress,
)
    mono_sys = _hc_system(problem, warm_up_method)
    return _solve_monodromy_warmup(
        mono_sys, warm_up_method, ComplexF64.(start_parameters); show_progress
    )
end

function _solve_warmup(
    problem::HomotopyContinuationProblem,
    sys::HC.System,
    warm_up_method::DecoupledHomotopy,
    start_parameters;
    show_progress,
)
    sols = _solve_decoupled_warmup(problem, warm_up_method, start_parameters; show_progress)
    return sols, start_parameters
end

"Uses HomotopyContinuation to solve `problem` at specified `parameter_values`."
function _get_raw_solution(
    problem::HomotopyContinuationProblem,
    method::Union{WarmUp,DecoupledHomotopy},
    parameter_values;
    show_progress,
)
    warm_up_method = method isa WarmUp ? method.warm_up_method : method
    sys = _hc_system(problem, method)

    start_parameters = if isempty(method.start_parameters)
        random_start_parameters(parameter_values)
    else
        method.start_parameters
    end

    start_sols, p_start = _solve_warmup(
        problem, sys, warm_up_method, start_parameters; show_progress
    )
    _polish_solutions!(start_sols, sys, p_start; thread=thread(method))

    targets_vec = vec(parameter_values)
    sweep_alg = HC.ParameterSweep(
        start_sols,
        p_start => targets_vec;
        transform_result=(r, _) -> HC.solutions(r),
        tracker_options=tracker(method),
        endgame_options=endgame(method),
    )
    raw_vec = HC.solve(sys, sweep_alg; show_progress, alg_default_options(method)...)
    raw_solutions = reshape(raw_vec, size(parameter_values)...)

    if method.check_zero
        Threads.@threads for i in eachindex(parameter_values)
            any(is_zero.(raw_solutions[i])) && continue
            p = parameter_values[i]
            zero_root = HC.newton(sys, zeros(ComplexF64, length(problem.variables)), p)
            if HC.is_success(zero_root) && is_zero(zero_root.x)
                push!(raw_solutions[i], zero_root.x)
            end
        end
    end

    return raw_solutions
end

function _get_raw_solution(
    problem::HomotopyContinuationProblem, method::Monodromy, parameter_values; show_progress
)
    wu = WarmUp(;
        warm_up_method=method,
        start_parameters=method.start_parameters,
        thread=thread(method),
        tracker_options=tracker(method),
        endgame_options=endgame(method),
        compile=compile(method),
        seed=seed(method),
    )
    return _get_raw_solution(problem, wu, parameter_values; show_progress)
end

"Uses HomotopyContinuation to solve `problem` at specified `parameter_values`."
function _get_raw_solution(
    problem::HomotopyContinuationProblem,
    method::Union{TotalDegree,Polyhedral},
    parameter_values;
    show_progress,
)
    sys = _hc_system(problem, method)
    use_complex = method isa Polyhedral && method.complex_coordinates
    pairs = use_complex ? _quadrature_pairs(problem) : Tuple{Int,Int}[]
    solve_sys = if isempty(pairs)
        sys
    else
        _complex_coordinate_system(problem.system, pairs; compile=compile(method))
    end
    result_full = Vector{Vector{Vector{ComplexF64}}}(undef, length(parameter_values))
    bar = if show_progress
        Progress(
            length(parameter_values);
            dt=1,
            desc="Solving via $(nameof(typeof(method))) homotopy ...",
            barlen=50,
        )
    else
        nothing
    end
    for i in eachindex(parameter_values) # do NOT thread this
        p = parameter_values[i]
        isnothing(bar) || ProgressMeter.next!(bar)
        result_full[i] = _solve_point(
            problem, sys, method, p; show_progress=false, pairs, solve_sys
        )
    end

    return reshape(result_full, size(parameter_values)...)
end

"Add `padding_value` to `solutions` in case their number changes in parameter space."
function pad_solutions(solutions::Solutions(T); padding_value=NaN) where {T}
    Ls = length.(solutions)
    nvars = length(first(Iterators.flatten(solutions))) # the first point may have none
    max_N = maximum(Ls) # length to be fixed
    padded_solutions = deepcopy(solutions)
    for (i, s) in enumerate(solutions)
        if Ls[i] < max_N
            padded_solutions[i] = vcat(
                solutions[i], [padding_value * ones(nvars) for k in 1:(max_N - length(s))]
            )
        end
    end
    return padded_solutions
end

function newton(prob::HomotopyContinuationProblem, soln::OrderedDict)
    vars = substitute_all(prob.variables, soln)
    pars = substitute_all(prob.parameters, soln)

    return HC.newton(prob.system, vars, pars)
end

"""
    newton(res::Result, soln::OrderedDict)
    newton(res::Result; branch, index)

Run a newton solver on `prob::HomotopyContinuationProblem` starting from the solution `soln` (indexable by `branch` and `index`).
Any variables/parameters not present in `soln` are set to zero.
"""
newton(res::Result, soln::OrderedDict) = newton(res.problem, soln)
newton(res::Result; branch, index) = newton(res, res[index][branch])
