"""
$(TYPEDSIGNATURES)

Calculate the Jacobian response spectrum for a given system. Computes the magnitude of the Jacobian response for stable solutions across specified frequency ranges.

# Arguments
- `res::Result`: Result object containing the system's solutions
- `nat_var::Num`: Natural variable to evaluate in the response
- `Ω_range`: Range of frequencies to evaluate
- `branch::Int` or `followed_branches::Vector{Int}`: Branch number(s) to analyze
- `show_progress=true`: Whether to show a progress bar

# Returns
- Array{P,2}: Complex response matrix where rows correspond to frequencies and columns to solutions
"""
function get_jacobian_response(
    res::Result{D,S,P}, nat_var::Num, Ω_range, branch::Int; show_progress=true
) where {D,S,P}
    stable = get_class(res, branch, "stable") # boolean array
    !any(stable) && error("Cannot generate a spectrum - no stable solutions!")

    spectrum = stability_spectrum(res)
    spectra = [JacobianSpectrum(res; branch, index=i, spectrum) for i in findall(stable)]
    C = Array{P,2}(undef, length(Ω_range), length(spectra))

    bar = if show_progress
        Progress(
            length(CartesianIndices(C));
            dt=1,
            desc="Diagonalizing the Jacobian for each solution ... ",
            barlen=50,
        )
    else
        nothing
    end
    # evaluate the Jacobians for the different values of noise frequency Ω
    _fill_response!(C, spectra, nat_var, Ω_range, bar)
    return C
end
function get_jacobian_response(
    res::Result{D,S,P},
    nat_var::Num,
    Ω_range,
    followed_branches::Vector{Int};
    show_progress=true,
    force=false,
) where {D,S,P}
    spectrum = stability_spectrum(res)
    spectra = [
        JacobianSpectrum(res; branch, index=i, force, spectrum) for
        (i, branch) in pairs(followed_branches)
    ]
    C = Array{P,2}(undef, length(Ω_range), length(spectra))

    bar = if show_progress
        Progress(
            length(CartesianIndices(C));
            dt=1,
            desc="Diagonalizing the Jacobian for each solution ... ",
            barlen=50,
        )
    else
        nothing
    end
    # evaluate the Jacobians for the different values of noise frequency Ω
    _fill_response!(C, spectra, nat_var, Ω_range, bar)
    return C
end

# The spectrum of `nat_var` is the same for every Ω, so it is looked up once per solution
# rather than once per (Ω, solution) entry of `C`.
function _fill_response!(C, spectra, nat_var::Num, Ω_range, bar)
    for (j, spectrum) in enumerate(spectra)
        s = spectrum[nat_var]
        for (i, Ω) in enumerate(Ω_range)
            C[i, j] = abs(evaluate(s, Ω))
            isnothing(bar) || next!(bar)
        end
    end
    return C
end

"""
$(TYPEDSIGNATURES)

Calculate the rotating frame Jacobian response for a given branch.
Computes the rotating frame Jacobian response by evaluating the eigenvalues of the
[`stability_spectrum`](@ref HarmonicSteadyState.stability_spectrum) and calculating the
response magnitude for each frequency in the range.

# Arguments
- `res::Result`: Result object containing the system's solutions
- `Ω_range`: Range of frequencies to evaluate
- `branch::Int`: Branch number to analyze
- `show_progress=true`: Whether to show a progress bar
- `damping_mod`: Damping modification parameter

# Returns
- Array{P,2}: Response matrix in the rotating frame

"""
function get_rotframe_jacobian_response(
    res::Result{D,S,P}, Ω_range, branch::Int; show_progress=true, damping_mod
) where {D,S,P}
    stable = get_class(res, branch, "stable")
    !any(stable) && error("Cannot generate a spectrum - no stable solutions!")
    stableidx = findall(stable)
    C = zeros(P, length(Ω_range), sum(stable))

    bar = if show_progress
        Progress(
            length(C);
            dt=1,
            desc="Solving the linear response ODE for each solution and input frequency ...",
            barlen=50,
        )
    else
        nothing
    end

    spectrum = stability_spectrum(res)
    for i in 1:sum(stable)
        s = get_variable_solutions(res; branch=branch, index=stableidx[i])
        λs = eigenmodes(spectrum, s).values
        for j in λs
            for k in 1:(size(C)[1])
                C[k, i] +=
                    1 / sqrt(
                        (imag(j)^2 - Ω_range[k]^2)^2 +
                        Ω_range[k]^2 * damping_mod^2 * real(j)^2,
                    )
            end
        end
        isnothing(bar) || next!(bar)
    end
    return C
end

"""
    eigenvalues(res::Result, branch; class=["physical"])

Calculate the eigenvalues of the [`stability_spectrum`](@ref HarmonicSteadyState.stability_spectrum)
of a `branch` for a one dimensional sweep in the [`Result`](@ref HarmonicSteadyState.Result)
struct. These are the eigenvalues of the Jacobian of the slow flow, or those of the quadratic
eigenvalue problem if the harmonic equations keep the second slow-time derivatives.

# Arguments
- `res::Result`: Result object containing solutions and jacobian information
- `branch`: Index of the solution branch to analyze
- `class=["physical"]`: Filter for solution classes to include, defaults to physical solutions

# Returns
- Vector of filtered eigenvalues along the solution branch

# Notes
- Currently only supports 1-dimensional parameter sweeps (D=1)
- Will throw an error if branch contains NaN values
- Eigenvalues are filtered based on the specified solution classes
"""
function eigenvalues(res::Result{D,S,P}, branch; class=["physical"]) where {D,S,P}
    filter = _get_mask(res, class)
    filter_branch = map(x -> getindex(x, branch), replace.(filter, 0 => NaN))

    D != 1 && error("For the moment only 1 dimension sweep are supported.")
    varied = Vector{P}(swept_parameters(res))

    spectrum = stability_spectrum(res)
    eigenvalues = map(eachindex(varied)) do i
        state = get_variable_solutions(res; branch=branch, index=i)
        if any(isnan, state)
            throw(
                ErrorException(
                    "The branch contains NaN values.
                    Likely, the branch has non-physical solutions in the parameter sweep"
                ),
            )
        end
        return eigenmodes(spectrum, state).values
    end
    eigenvalues_filtered = map(.*, eigenvalues, filter_branch)

    return eigenvalues_filtered
end

"""
    eigenvectors(res::Result, branch; class=["physical"])

Calculate the eigenvectors belonging to [`eigenvalues`](@ref) of a `branch` for a one
dimensional sweep in the [`Result`](@ref HarmonicSteadyState.Result) struct. Each holds the
perturbation of the harmonic variables and has unit length.

# Arguments
- `res::Result`: Result object containing solutions and jacobian information
- `branch`: Index of the solution branch to analyze
- `class=["physical"]`: Filter for solution classes to include, defaults to physical solutions

# Returns
- Vector of filtered eigenvectors along the solution branch

# Notes
- Currently only supports 1-dimensional parameter sweeps (D=1)
- Will throw an error if branch contains NaN values
- Eigenvectors are filtered based on the specified solution classes
"""
function eigenvectors(res::Result{D,S,P}, branch; class=["physical"]) where {D,S,P}
    filter = _get_mask(res, class)
    filter_branch = map(x -> getindex(x, branch), replace.(filter, 0 => NaN))

    D != 1 && error("For the moment only 1 dimension sweep are supported.")
    varied = Vector{P}(swept_parameters(res))

    spectrum = stability_spectrum(res)
    eigenvectors = map(eachindex(varied)) do i
        state = get_variable_solutions(res; branch=branch, index=i)
        if any(isnan, state)
            throw(
                ErrorException(
                    "The branch contains NaN values.
                    Likely, the branch has non-physical solutions in the parameter sweep"
                ),
            )
        end
        return eigenmodes(spectrum, state).vectors
    end
    eigvecs_filtered = map(.*, eigenvectors, filter_branch)

    return eigvecs_filtered
end

"""Evaluate the response matrix `resp` for the steady state `s` at (lab-frame) frequency `Ω`."""
function evaluate_response_matrix(resp::ResponseMatrix, s::StateDict, Ω)
    if !isempty(resp.blocks)
        n = length(resp.variables)
        vals = Float64[Float64(real(s[var])) for var in resp.symbols]
        M = zeros(ComplexF64, n, n)
        buf = Matrix{Float64}(undef, n, n)
        pow = one(ComplexF64)
        factor = im * ComplexF64(Ω)
        for blk! in resp.blocks
            blk!(buf, vals)
            M .+= pow .* buf
            pow *= factor
        end
        return M
    end
    values = cat([s[var] for var in resp.symbols], [Ω]; dims=1)
    f = resp.matrix
    return [Base.invokelatest(el, values) for el in f]
end

function _assemble_response_blocks(resp::ResponseMatrix, vals::Vector{Float64})
    n = length(resp.variables)
    mats = [Matrix{Float64}(undef, n, n) for _ in resp.blocks]
    for (k, blk!) in enumerate(resp.blocks)
        blk!(mats[k], vals)
    end
    return mats
end

function _solve_response_at!(
    rhs::Vector{ComplexF64},
    M_buf::Matrix{ComplexF64},
    mats::Vector{Matrix{Float64}},
    force_pert::Vector{ComplexF64},
    Δ::Number,
)
    fill!(M_buf, zero(ComplexF64))
    pow = one(ComplexF64)
    factor = im * ComplexF64(Δ)
    @inbounds for mat in mats
        for i in eachindex(M_buf, mat)
            M_buf[i] += pow * mat[i]
        end
        pow *= factor
    end
    copyto!(rhs, force_pert)
    ldiv!(lu!(M_buf; check=false), rhs)
    return rhs
end

## THIS NEEDS REVISING
function _evaluate_response_vector(rmat::ResponseMatrix, s::StateDict, Ω)
    m = evaluate_response_matrix(rmat, s, Ω)
    n = size(m, 1)
    force_pert = ComplexF64[isodd(k) ? 1.0 + 0.0im : 0.0 + 1.0im for k in 1:n]
    return ldiv!(lu!(m; check=false), force_pert)
end

"""
$(TYPEDSIGNATURES)

For `rmat` and a solution dictionary `s`,
calculate the total response to a perturbative force at frequency `Ω`.

"""
function get_response(rmat::ResponseMatrix, s::StateDict, Ω)
    if !isempty(rmat.blocks)
        n = length(rmat.variables)
        vals = Float64[Float64(real(s[var])) for var in rmat.symbols]
        mats = _assemble_response_blocks(rmat, vals)
        force_pert = ComplexF64[isodd(k) ? 1.0 + 0.0im : 0.0 + 1.0im for k in 1:n]
        M_buf = Matrix{ComplexF64}(undef, n, n)
        rhs1 = Vector{ComplexF64}(undef, n)
        rhs2 = Vector{ComplexF64}(undef, n)
        uv_pairs = _get_uv_pairs(rmat.variables)
        a_indices = _get_as(rmat.variables)
        ω_pairs = Float64[
            Float64(
                real(
                    SymbolicUtils.unwrap_const(
                        unwrap(substitute_all(rmat.variables[p[1]].ω, s))
                    ),
                ),
            ) for p in uv_pairs
        ]
        return _get_response_from_blocks(
            mats, uv_pairs, ω_pairs, a_indices, force_pert, M_buf, rhs1, rhs2, Ω
        )
    end
    resp = 0.0

    # uv-type
    for pair in _get_uv_pairs(rmat.variables)
        u, v = rmat.variables[pair]
        this_ω = SymbolicUtils.unwrap_const(unwrap(substitute_all(u.ω, s)))
        uv1 = _evaluate_response_vector(rmat, s, Ω - this_ω)[pair]
        uv2 = _evaluate_response_vector(rmat, s, -Ω + this_ω)[pair]
        resp += sqrt(_plusamp(uv1)^2 + _minusamp(uv2)^2)
    end

    # a-type variables
    for a_idx in _get_as(rmat.variables)
        a = rmat.variables[a_idx]
        uv1 = _evaluate_response_vector(rmat, s, Ω)[a]
        uv2 = _evaluate_response_vector(rmat, s, -Ω)[a]
        resp += sqrt(_plusamp(uv1)^2 + _minusamp(uv2)^2)
    end
    return resp
end

function _get_response_from_blocks(
    mats::Vector{Matrix{Float64}},
    uv_pairs,
    ω_pairs::Vector{Float64},
    a_indices,
    force_pert::Vector{ComplexF64},
    M_buf::Matrix{ComplexF64},
    rhs1::Vector{ComplexF64},
    rhs2::Vector{ComplexF64},
    Ω,
)
    resp = 0.0
    # Reuse the linear solve across pairs sharing the same harmonic frequency ω
    last_ω = NaN
    for (idx, pair) in enumerate(uv_pairs)
        this_ω = ω_pairs[idx]
        if this_ω != last_ω
            _solve_response_at!(rhs1, M_buf, mats, force_pert, Ω - this_ω)
            _solve_response_at!(rhs2, M_buf, mats, force_pert, -Ω + this_ω)
            last_ω = this_ω
        end
        p1, p2 = pair[1], pair[2]
        u1, v1 = rhs1[p1], rhs1[p2]
        u2, v2 = rhs2[p1], rhs2[p2]
        p_amp = abs2(u1) + abs2(v1) - 2 * (imag(u1) * real(v1) - real(u1) * imag(v1))
        m_amp = abs2(u2) + abs2(v2) + 2 * (imag(u2) * real(v2) - real(u2) * imag(v2))
        resp += sqrt(p_amp^2 + m_amp^2)
    end
    for a_idx in a_indices
        _solve_response_at!(rhs1, M_buf, mats, force_pert, Ω)
        _solve_response_at!(rhs2, M_buf, mats, force_pert, -Ω)
        u1, v1 = rhs1[a_idx], zero(ComplexF64)
        u2, v2 = rhs2[a_idx], zero(ComplexF64)
        p_amp = abs2(u1)
        m_amp = abs2(u2)
        resp += sqrt(p_amp^2 + m_amp^2)
    end
    return resp
end

# formulas to obtain up- and down- converted frequency components when going from the
# rotating frame into the lab frame
_plusamp(uv) = norm(uv)^2 - 2 * (imag(uv[1]) * real(uv[2]) - real(uv[1]) * imag(uv[2]))
_minusamp(uv) = norm(uv)^2 + 2 * (imag(uv[1]) * real(uv[2]) - real(uv[1]) * imag(uv[2]))
