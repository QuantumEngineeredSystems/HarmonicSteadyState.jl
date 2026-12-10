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
