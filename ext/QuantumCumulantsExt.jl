module QuantumCumulantsExt

using QuantumCumulants: QuantumCumulants, average, meanfield, MeanfieldEquations
using QuantumCumulants.SecondQuantizedAlgebra: QField, QAdd, is_create, is_destroy
using Symbolics: Symbolics, parse_expr_to_symbolic, Num, expand
using HarmonicSteadyState: HarmonicSteadyState, Result, ResponseFrame
using QuestBase: QuestBase
using OrderedCollections: OrderedDict

export HomotopyContinuationProblem

function find_conjugate_pairs(ops)
    pairs = Tuple{Int,Int}[]
    for i in 1:length(ops)
        for j in i:length(ops)
            if isequal(ops[i], ops[j]')
                push!(pairs, (i, j))
            end
        end
    end
    return pairs
end

function replace_to_reals(eqs::Vector{String}, ops_av::Vector{String}, conjugate_pairs)
    f(i) = isodd(i) ? "+" : "-" # ⟨a⟩ = aᵣ + i aᵢ
    replacements = Pair{String,String}[]
    variables = String[]
    averages = Tuple{Int,String,Bool}[] # operator, name and realness of each average
    # prefactor = "√(2/(ħ))" # should contain frequency when we have multiple kinds of bosons

    foreach(conjugate_pairs) do pair
        is_real = isequal(pair...)
        op_pair = ops_av[pair[1]]
        op_name = replace(
            op_pair, "⟨" => "", "⟩" => "", "*" => "", "′" => "⁺", "'" => "⁺", " " => ""
        )
        op_r = op_name * "ᵣ"
        op_i = op_name * "ᵢ"

        push!(variables, op_r)
        is_real || push!(variables, op_i)
        push!(averages, (pair[1], op_name, is_real))
        conj_replace = map(eachindex(pair)) do i
            op = ops_av[pair[i]] # ∨ f(i) contains "+" or "-"
            return op => if is_real
                "(" * op_r * ")"
            else
                "(" * op_r * " $(f(i)) im*" * op_i * ")"
            end
        end
        if isequal(pair...)
            push!(replacements, conj_replace[1])
        else
            push!(replacements, conj_replace...)
        end
    end

    return variables, averages, replace.(eqs, replacements...)
end

function convert_to_symbolics(equations, ops_av, conjugate_pairs)
    eqs_str = string.(equations)
    ops_str = string.(ops_av)

    vars, averages, eqs_re = replace_to_reals(eqs_str, ops_str, conjugate_pairs)
    eqs_expr = Meta.parse.(eqs_re)
    vars_expr = Meta.parse.(vars)
    eqs_symbolic = [parse_expr_to_symbolic(eq, @__MODULE__) for eq in eqs_expr]
    vars_symbolic = [parse_expr_to_symbolic(v, @__MODULE__) for v in vars_expr]
    return vars_symbolic, averages, eqs_symbolic
end

function compute_real_equations(eqs::MeanfieldEquations)
    ops = union(eqs.operators, [c' for c in eqs.operators])
    ops_av = average.(ops)
    conjugate_pairs = find_conjugate_pairs(ops)

    # the equation of each average, in the order of the averages
    equations = map(conjugate_pairs) do (i, _)
        k = findfirst(o -> isequal(o, ops[i]), eqs.operators)
        isnothing(k) && error("The mean-field equations have no equation for $(ops[i]).")
        return eqs.equations[k].rhs
    end
    vars, averages, eqs_complex = convert_to_symbolics(equations, ops_av, conjugate_pairs)

    # the real part of each equation, then the imaginary part unless the average is real
    eqs_real = Num[]
    for ((_, name, is_real), eq) in zip(averages, expand.(eqs_complex))
        push!(eqs_real, real(eq))
        if is_real
            iszero(imag(eq)) || error("The equation of the real average $name is complex.")
        else
            push!(eqs_real, imag(eq))
        end
    end
    return eqs_real, Num.(vars), ops, averages
end

function add_iv(eqs, vars, iv)
    var_new = map(vars) do var
        return QuestBase.declare_variable(string(var), iv)
    end
    subs = Dict(zip(vars, var_new))
    eqs_new = QuestBase.substitute_all(eqs, subs)
    return eqs_new, var_new
end

function HarmonicSteadyState.HomotopyContinuationProblem(
    MFeqs::MeanfieldEquations, parameters, swept, fixed; frequencies=Dict()
)
    # through the harmonic equations, so the problem retains the quadratures of the averages
    return HarmonicSteadyState.HomotopyContinuationProblem(
        QuestBase.HarmonicEquation(MFeqs, parameters; frequencies),
        OrderedDict(swept),
        OrderedDict(fixed),
    )
end

"""
    HarmonicEquation(eqs::MeanfieldEquations, parameters; frequencies=Dict())

The mean-field equations `eqs` as harmonic equations in the real and imaginary parts of the
averages, `⟨a⟩ = aᵣ + i aᵢ`, with `d(aᵣ) ~ …` as in the harmonic equations of a
`DifferentialEquation`. A complex average is a `RealPart` and `ImaginaryPart` pair, and a
real average, such as `⟨a⁺a⟩`, a zero harmonic. The averages are written in the frame of
`eqs`, whose frequency is unknown unless given by `frequencies`, a dictionary from operators
to the frequency of their frame, e.g. `Dict(a => ω_d)` for a mode `a` driven at `ω_d`. Each
average rotates at the sum of the frequencies of its operators, with a minus sign for
adjoints, which may vanish, as for `⟨a⁺b⟩` of two modes in the same frame. A complex average
whose frequencies are not all given has an unknown frame, so its response has no lab frame.

A mode `c` is forced by the coherent input `ξ` of input-output theory, `ċ = … + ξ`, which
also drives the higher moments of `c`. The equation of any other average is forced on its own.
"""
function QuestBase.HarmonicEquation(
    MFeqs::MeanfieldEquations, parameters; frequencies=Dict()
)
    eqs_real, raw_vars, ops, averages = compute_real_equations(MFeqs)
    equations_lhs, vars = eqs_real, raw_vars
    check_frequencies(frequencies, ops, parameters)
    @assert length(equations_lhs) == length(vars) "After conversion to real equations, the number of equations and variables are not the same. Please report an issue with a minimal working example."
    equations_lhs, vars = add_iv(equations_lhs, vars, MFeqs.iv)

    eqs_jac, vars_jac = QuestBase.remove_brackets(equations_lhs, vars)
    jac = HarmonicSteadyState.get_Jacobian(eqs_jac, vars_jac)

    # the variables come in the order of the averages, the real part before the imaginary
    hvars = QuestBase.HarmonicVariable[]
    for (op_index, name, is_real) in averages
        natural = QuestBase.declare_variable(name, MFeqs.iv)
        parts = is_real ? (vars[length(hvars) + 1],) : vars[length(hvars) .+ (1:2)]
        kinds = if is_real
            (QuestBase.ZeroHarmonic,)
        else
            (QuestBase.RealPart, QuestBase.ImaginaryPart)
        end
        # an unknown frame frequency is a symbol of its own, never a parameter
        ω = if is_real
            Num(0)
        elseif has_frame(ops[op_index], frequencies)
            frame_frequency(ops[op_index], frequencies)
        else
            Symbolics.variable(Symbol(:ω_frame_, name))
        end
        foreach(parts, kinds) do var, kind
            return push!(hvars, QuestBase.HarmonicVariable(Num(var), "", kind, ω, natural))
        end
    end

    equations_lhs = map(enumerate(vars)) do (idx, var)
        dvar = QuestBase.d(var, MFeqs.iv)
        return dvar ~ equations_lhs[idx] # derivatives on the left, as in HarmonicBalance
    end

    forcing = Num.(
        first(add_iv(input_forcing(MFeqs, averages, ops, eqs_real), raw_vars, MFeqs.iv))
    )
    # retain `MFeqs` as the source system, such that downstream code can tell the harmonic
    # equations did not come from a second order `DifferentialEquation` in the lab frame
    return QuestBase.HarmonicEquation(
        equations_lhs, hvars, Num.(parameters), jac, forcing, MFeqs
    )
end

"""
The forcing of the real mean-field equations `eqs_real` of `MFeqs`, with `averages` and `ops`
as returned by [`compute_real_equations`](@ref). The average of a mode `c`, or of `c⁺`, is
forced by the coherent input `ξ` of input-output theory, `ċ = … + ξ`, entered as the
Hamiltonian `i(ξ c⁺ - ξ* c)`. It thereby drives the higher moments of `c` too, as
`d⟨c c⟩/dt = … + 2ξ⟨c⟩`. Any other average is forced on its own equation.
"""
function input_forcing(MFeqs, averages, ops, eqs_real)
    n = length(eqs_real)
    forcing = Num[i == j for i in 1:n, j in 1:n]
    H = MFeqs.hamiltonian
    inputs = Tuple{Int,Num,Num,Int}[] # real part of the average, its input, and the sign of ξᵢ
    first_part = 1
    for (op_index, name, is_real) in averages
        part = first_part
        first_part += is_real ? 1 : 2
        mode = factors(ops[op_index])
        (is_real || length(mode) != 1) && continue
        is_destroy(only(mode)) || is_create(only(mode)) || continue
        c = is_destroy(only(mode)) ? only(mode) : only(mode)'
        ξᵣ, ξᵢ = Symbolics.variable(Symbol(:ξ_in_, name, :_r)),
        Symbolics.variable(Symbol(:ξ_in_, name, :_i))
        H += im * ((ξᵣ + im * ξᵢ) * c' - (ξᵣ - im * ξᵢ) * c)
        # the input on ⟨c⁺⟩ is the conjugate of that on ⟨c⟩
        push!(inputs, (part, ξᵣ, ξᵢ, is_destroy(only(mode)) ? 1 : -1))
    end
    isempty(inputs) && return forcing

    probed = meanfield(
        MFeqs.operators,
        H,
        MFeqs.jumps;
        Jdagger=MFeqs.jumps_dagger,
        rates=MFeqs.rates,
        order=MFeqs.order,
        iv=MFeqs.iv,
    )
    probed_real = first(compute_real_equations(probed))
    unprobed = Dict(ξ => 0 for (_, ξᵣ, ξᵢ, _) in inputs for ξ in (ξᵣ, ξᵢ))
    reproduced = map(probed_real, eqs_real) do probed_eq, eq
        return iszero(expand(QuestBase.substitute_all(probed_eq, unprobed) - eq))
    end
    all(reproduced) || error(
        "The mean-field equations, derived again with an input on each mode, differ from \
        the given ones, so the input cannot be added to them. Please report an issue with \
        a minimal working example.",
    )
    for (part, ξᵣ, ξᵢ, sign) in inputs
        forcing[:, part] = Symbolics.derivative.(probed_real, ξᵣ)
        forcing[:, part + 1] = sign .* Symbolics.derivative.(probed_real, ξᵢ)
    end
    return forcing
end

"""
Throw an error unless each key of `frequencies` is an operator of `ops`, given once, with a
frequency in terms of `parameters`.
"""
function check_frequencies(frequencies, ops, parameters)
    operators = unique(reduce(vcat, factors.(ops)))
    for (o, ω) in frequencies
        any(f -> isequal(f, o), operators) ||
            error("$o in `frequencies` is not an operator of the mean-field equations.")
        any(k -> isequal(k, o'), keys(frequencies)) &&
            error("Both $o and its adjoint are in `frequencies`; give the frequency once.")
        unknown = filter(
            v -> !any(p -> isequal(p, v), parameters), Symbolics.get_variables(ω)
        )
        isempty(unknown) || error(
            "The frequency $ω of $o depends on $(join(unknown, ", ")), which is not among \
            the parameters.",
        )
    end
    return nothing
end

"Whether `frequencies` gives the frame frequency of every operator of the monomial `op`."
function has_frame(op, frequencies)
    return all(factors(op)) do factor
        return any(o -> isequal(o, factor) || isequal(o, factor'), keys(frequencies))
    end
end

"""
The frequency at which the average of the monomial `op` rotates in the lab frame: the sum of
the frame frequencies in `frequencies` of its operators, with a minus sign for adjoints.
"""
function frame_frequency(op, frequencies)
    return sum(factors(op); init=Num(0)) do factor
        return sum(frequencies; init=Num(0)) do (o, ω)
            return if isequal(o, factor)
                ω
            elseif isequal(o, factor')
                -ω
            else
                Num(0)
            end
        end
    end
end

"The operators of the monomial `op`."
factors(op::QAdd) = first(only(op)).ops
factors(op) = [op]

"The natural variable of `res` for the average of the operator `op`."
function natural_variable(res::Result, op::QField)
    name = natural_variable_name(op)
    eom = source_harmonic_equation(res)
    iv = only(QuestBase.get_independent_variables(eom))
    natural = QuestBase.declare_variable(name, iv)
    stored(x) = any(hv -> isequal(hv.natural_variable, x), eom.variables)
    adjoint = natural_variable_name(op')
    stored(natural) ||
        !stored(QuestBase.declare_variable(adjoint, iv)) ||
        error(
            "The average of $op is stored as that of its adjoint, $adjoint, which comes \
            first in the operators of the mean-field equations. Select $(op') instead, or \
            list $op first."
        )
    return natural
end
"The name of the natural variable of the average of `op`."
function natural_variable_name(op)
    return replace(
        string(average(op)),
        "⟨" => "",
        "⟩" => "",
        "*" => "",
        "′" => "⁺",
        "'" => "⁺",
        " " => "",
    )
end

function source_harmonic_equation(res::Result)
    return HarmonicSteadyState._harmonic_equation(res, "select the average of an operator")
end

for f in (:get_susceptibility, :get_noise_spectrum)
    @eval function HarmonicSteadyState.$f(
        res::Result, op::QField, branch, frame::ResponseFrame; kwargs...
    )
        return HarmonicSteadyState.$f(
            res, natural_variable(res, op), branch, frame; kwargs...
        )
    end
end

end
