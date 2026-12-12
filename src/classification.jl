"""
$(TYPEDSIGNATURES)

Creates a solution class in `res` using the function `func` (parsed into Symbolics.jl input).
The new class is labeled with `name` and stored under `res.classes[name]`.
By default, only physical (real) solutions are classified, and `false` is returned for the rest.
To also classify complex solutions, set `physical=false`.

# Example
```julia
# solve a previously-defined problem
res = get_steady_states(problem, swept_parameters, fixed_parameters)

# classify, store in result.classes["large_amplitude"]
classify_solutions!(res, "sqrt(u1^2 + v1^2) > 1.0" , "large_amplitude")
```

"""
function classify_solutions!(
    res::Result, func::Union{String,Function}, name::String; physical=true
)
    values = classify_solutions(res, func; physical)
    return res.classes[name] = values
end

"""
$(TYPEDSIGNATURES)

Classifies solutions in `res` using the function `func`.
If `physical` is true, only physical solutions are classified.
"""
function classify_solutions(res::Result, func; physical=true)
    func = isa(func, Function) ? func : _build_substituted(func, res)
    if physical
        f_comp(soln) = _is_physical(soln) && func(real.(soln))
        return transform_solutions(res, f_comp)

    else
        return transform_solutions(res, func)
    end
end

"""
$(TYPEDSIGNATURES)

Returns an array of booleans classifying `branch` in the solutions in `res`
according to `class`.
"""
function get_class(res::Result, branch::Int64, class::String)
    return branch_values = getindex.(res.classes[class], branch)
end

"""
$(TYPEDSIGNATURES)

Returns an array of booleans classifying each branch in the solutions in `res`
according to `class`.
"""
function get_class(soln::Result, class::String)
    return [get_class(soln, b, class) for b in 1:length(first(soln.solutions))]
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` of the Result `res` is physical (real number).
`im_tol` : an absolute threshold to distinguish real/complex numbers.
"""
function is_physical(soln::StateDict, res::Result)
    var_values = [getindex(soln, v) for v in res.problem.variables]
    return _is_physical(var_values)
end

_is_physical(soln; im_tol=IM_TOL) = all(x -> !isnan(x) && abs(imag(x)) < im_tol, soln)
_is_physical(res::Result) = classify_solutions(res, _is_physical)

"""
$(TYPEDSIGNATURES)

The spectrum deciding the stability of the steady states in `res`: a
[`PolynomialSpectrum`](@ref) if the harmonic equations keep slow-time derivatives beyond the
first, a [`FirstOrderSpectrum`](@ref) of `res.jacobian` otherwise. Limit cycles keep
the gauge-fixed Jacobian they were solved with, and problems entered as explicit equations
carry no harmonic equations to take the derivative blocks from.
"""
stability_spectrum(res::Result) = res.spectrum

# the spectrum of the steady states of `problem` at the `fixed` parameters, built once when
# its `Result` is constructed
function stability_spectrum(problem::HomotopyContinuationProblem, fixed)
    return stability_spectrum(problem, fixed, source(problem))
end
function stability_spectrum(problem::HomotopyContinuationProblem, fixed, ::Nothing)
    return FirstOrderSpectrum(problem.jacobian)
end
function stability_spectrum(
    problem::HomotopyContinuationProblem, fixed, eom::HarmonicEquation
)
    any(hv -> hv.kind == LimitCycleFrequency, eom.variables) &&
        return FirstOrderSpectrum(problem.jacobian)
    hvs = eom.variables
    natural = [hv.natural_variable for hv in hvs]
    families = unique(natural)
    indices = Dict(x => findall(isequal(x), natural) for x in families)
    own(x) = indices[x]
    rotated(x) = any(i -> !isequal(hvs[i].ω, 0), own(x))
    orders = Dict(x => natural_order(source(eom), x) for x in filter(rotated, families))
    # A rotated natural variable has as many Floquet exponents as the order of its equation,
    # twice for the real and imaginary parts of a complex variable, if its harmonic equations
    # keep that order (`slow`), which makes them Hill's method; the slow flow,
    # which keeps less, has as many as eigenvalues. One that is not rotated has no copies.
    function exponents(x, slow::Int)
        rotated(x) || return length(own(x)) * slow
        order = orders[x]
        parts = any(i -> hvs[i].kind == RealPart, own(x)) ? 2 : 1
        return slow >= order ? parts * order : length(own(x)) * slow
    end
    # without copies to drop, the eigenvalues of the Jacobian are the exponents
    copies(slow) = any(x -> exponents(x, slow(x)) < length(own(x)) * slow(x), families)
    first_order = slow_order(eom) <= 1 && !copies(x -> 1)
    first_order && return FirstOrderSpectrum(problem.jacobian)
    rules = fixed
    # at the fixed parameters, a variable may lose its highest derivatives, e.g. a zero mass
    Js = [substitute_all(_get_J_matrix(eom; order), rules) for order in 0:slow_order(eom)]
    while length(Js) > 2 && all(iszero, last(Js))
        pop!(Js)
    end
    function slow(x)
        order = findlast(J -> any(!iszero, J[:, own(x)]), Js) - 1
        order > 0 || throw(
            ArgumentError(
                "$x has no slow-time derivative at the fixed parameters, so its equation is algebraic and has no stability spectrum.",
            ),
        )
        return order
    end
    length(Js) > 2 || copies(slow) || return FirstOrderSpectrum(problem.jacobian)
    unrotated = findall(i -> !rotated(natural[i]), eachindex(hvs))
    unrotated_exponents = sum(
        x -> exponents(x, slow(x)), filter(!rotated, families); init=0
    )
    rotated_exponents = sum(x -> exponents(x, slow(x)), filter(rotated, families); init=0)
    sym_order = _free_symbols(problem)
    harmonics = Num[hv.ω for hv in hvs]
    reference, spacing = copy_spacing(substitute_all(harmonics, rules))
    quadratures = map(findall(hv -> hv.kind == CosineQuadrature, hvs)) do c
        q = findfirst(hvs) do hv
            return hv.kind == SineQuadrature &&
                   isequal(hv.natural_variable, hvs[c].natural_variable) &&
                   isequal(hv.ω, hvs[c].ω)
        end
        isnothing(q) && throw(
            ArgumentError("The cosine quadrature $(hvs[c].name) has no sine quadrature."),
        )
        return (c, q)
    end
    complex_pairs = [
        (i, imaginary_partner(hvs, hvs[i])) for i in findall(hv -> hv.kind == RealPart, hvs)
    ]
    return PolynomialSpectrum(
        compile_matrix(reduce(hcat, Js), sym_order; rules),
        length(Js) - 1,
        compile_matrix(reshape(harmonics, :, 1), sym_order; rules),
        reference,
        spacing,
        quadratures,
        complex_pairs,
        findall(hv -> hv.kind == ZeroHarmonic, hvs),
        unrotated,
        unrotated_exponents,
        rotated_exponents,
    )
end

"The order of the natural equation of `x`, a variable or a complex variable of `diff_eq`."
function natural_order(diff_eq::DifferentialEquation, x::Num)
    return QuestBase.derivative_order(diff_eq, first(QuestBase.parts(diff_eq, x)))
end

"The order of the highest slow-time derivative of a harmonic variable in `eom`."
function slow_order(eom::HarmonicEquation)
    return maximum(values(QuestBase.derivative_orders(eom)); init=0)
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` of the Result `res` is stable.
Stable solutions are real and have all eigenvalues of their stability spectrum
Re(λ) <= 0.
`im_tol` : an absolute threshold to distinguish real/complex numbers.
`rel_tol`: Re(λ) considered <=0 if real.(λ) < rel_tol*abs(λmax)
"""
function is_stable(soln::StateDict, res::Result; kwargs...)
    return _is_stable(collect(values(soln)), stability_spectrum(res); kwargs...)
end

"""
$(TYPEDSIGNATURES)

Returns a function that checks if a solution is stable.
"""
function _is_stable(res::Result; kwargs...)
    spectrum = stability_spectrum(res)
    return _isit(soln) = _is_stable(soln, spectrum; kwargs...)
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` is stable, with `spectrum` its stability spectrum.
"""
function _is_stable(soln, spectrum; rel_tol=1e-10)
    _is_physical(soln) || return false
    λs = spectrum(soln)
    isempty(λs) && return false
    scale = maximum(Iterators.map(abs, λs))
    return all(x -> real(x) < rel_tol * scale, λs)
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` of the Result `res` is Hopf-unstable.
Hopf-unstable solutions are real and unstable, with exactly two eigenvalues of their
stability spectrum in the right half-plane, which are complex conjugates of each other.

`im_tol` : an absolute threshold to distinguish real/complex numbers.
"""
function is_Hopf_unstable(soln::StateDict, res::Result)
    return _is_Hopf_unstable(collect(values(soln)), stability_spectrum(res))
end

"""
$(TYPEDSIGNATURES)

Returns a function that checks if a solution is Hopf-unstable.
"""
function _is_Hopf_unstable(res::Result)
    spectrum = stability_spectrum(res)
    return _isit(soln) = _is_Hopf_unstable(soln, spectrum)
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` is Hopf-unstable, with `spectrum` its stability spectrum.
The instability is judged as for the `"stable"` class, so that no solution is both.
"""
function _is_Hopf_unstable(soln, spectrum; rel_tol=1e-10)
    _is_physical(soln) || return false  # the solution is unphysical anyway
    λs = spectrum(soln)
    isempty(λs) && return false
    scale = maximum(Iterators.map(abs, λs))
    unstable = filter(x -> real(x) >= rel_tol * scale, λs)
    return length(unstable) == 2 && abs(conj(unstable[1]) - unstable[2]) < IM_TOL
end

"""
$(TYPEDSIGNATURES)

Create binary classification of the solutions, where each solution point receives an identifier based
on its permutation of stable branches (allows to distinguish between different phases, which may
have the same number of stable solutions). It works by converting each bitstring
`[is_stable(solution_1), is_stable(solution_2), ...,]` into unique labels.
"""
function classify_binaries!(res::Result)
    # mapping of binary string (stable or not) for each solution set to integer.
    # Sensitive to ordering!
    bin_label = bitarr_to_int.(clean_bitstrings(res))

    # renormalize labels with numbers from 1 to length(unique(label))
    for (idx, el) in enumerate(unique(bin_label))
        bin_label[findall(x -> x == el, bin_label)] .= idx
    end
    return res.binary_labels .= bin_label
end

"""
$(TYPEDSIGNATURES)

Removes unphysical solutions from the bitstrings in `res`.
"""
function clean_bitstrings(res::Result)
    return [
        [el for el in bit_string[phys_string]] for
        (bit_string, phys_string) in zip(res.classes["stable"], res.classes["physical"])
    ] #remove unphysical solutions from strings
end; #remove unphysical solutions from strings

"""
$(TYPEDSIGNATURES)

Converts a bit array to an integer.
"""
function bitarr_to_int(arr)
    return sum(arr .* (2 .^ collect((length(arr) - 1):-1:0)))
end

"""
$(TYPEDSIGNATURES)

Removes all solution branches from `res` where NONE of the solution falls into `class`.
Typically used to filter out unphysical solutions to prevent huge file sizes.
"""
function filter_result!(res::Result, class::String)
    bools = [any(getindex.(res.classes[class], i)) for i in 1:branch_count(res)]
    res.solutions = [s[bools] for s in res.solutions]
    for c in keys(res.classes)
        res.classes[c] = [s[bools] for s in res.classes[c]]
    end
end

"""
$(TYPEDSIGNATURES)

Classifies solutions in `result` using default classes: "physical", "stable, "Hopf".
"""
function _classify_default!(result)
    classify_solutions!(result, _is_physical, "physical")
    classify_solutions!(result, _is_stable(result), "stable")
    classify_solutions!(result, _is_Hopf_unstable(result), "Hopf")
    order_branches!(result, ["physical", "stable"]) # shuffle the branches to have relevant ones first
    classify_binaries!(result) # assign binaries to solutions depending on which branches are stable
    return nothing
end
