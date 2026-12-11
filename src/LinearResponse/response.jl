"""
    eigenmodes(res::Result, branch; class=["physical"])

The eigenvalues of the [`stability_spectrum`](@ref HarmonicSteadyState.stability_spectrum)
at each point of a `branch` of a one-dimensional sweep in the
[`Result`](@ref HarmonicSteadyState.Result), with the eigenvectors that belong to them, as a
`LinearAlgebra.Eigen` per point. These are the eigenvalues of the Jacobian of the slow flow,
or the Floquet exponents of the polynomial eigenvalue problem if the harmonic equations keep
higher slow-time derivatives. Each eigenvector holds the perturbation of the harmonic
variables and has unit length. At points outside `class`, both are `NaN`.

Throws if the branch has `NaN` values, e.g. non-physical solutions within the sweep.
"""
function HarmonicSteadyState.eigenmodes(
    res::Result{D,S,P}, branch; class=["physical"]
) where {D,S,P}
    D != 1 && error("For the moment only 1 dimension sweep are supported.")
    filter = _get_mask(res, class)
    filter_branch = map(x -> getindex(x, branch), replace.(filter, 0 => NaN))
    spectrum = stability_spectrum(res)
    return map(eachindex(swept_parameters(res))) do i
        state = get_variable_solutions(res; branch=branch, index=i)
        any(isnan, state) && error(
            "The branch contains NaN values. Likely, the branch has non-physical solutions \
            in the parameter sweep.",
        )
        modes = eigenmodes(spectrum, state)
        return Eigen(modes.values .* filter_branch[i], modes.vectors .* filter_branch[i])
    end
end

"""
    eigenvalues(res::Result, branch; class=["physical"])

The eigenvalues of [`eigenmodes`](@ref HarmonicSteadyState.eigenmodes) at each point of a
`branch` of a one-dimensional sweep, `NaN` outside `class`.
"""
function eigenvalues(res::Result, branch; class=["physical"])
    return [modes.values for modes in eigenmodes(res, branch; class)]
end
