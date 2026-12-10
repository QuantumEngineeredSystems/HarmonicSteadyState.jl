module QuantumCumulantsExt

using QuantumCumulants: QuantumCumulants, average, meanfield, MeanfieldEquations
using QuantumCumulants.SecondQuantizedAlgebra: QField, QAdd
using Symbolics: Symbolics, Num, expand
using SymbolicUtils: SymbolicUtils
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

"""
The real variables of the averages `ops_av` of the conjugate pairs of operators
`conjugate_pairs`, `⟨a⟩ = aᵣ + i aᵢ` for a complex average and `⟨a⁺a⟩ = a⁺aᵣ` for a real one,
with the name, operator index and realness of each average, and the right-hand sides
`equations` in these variables.
"""
function convert_to_symbolics(equations, ops_av, conjugate_pairs)
    variables = Num[]
    averages = Tuple{Int,String,Bool}[] # operator, name and realness of each average
    values = Dict{Any,Union{Num,Complex{Num}}}()
    for (i, j) in conjugate_pairs
        name = replace(
            string(ops_av[i]),
            "⟨" => "",
            "⟩" => "",
            "*" => "",
            "′" => "⁺",
            "'" => "⁺",
            " " => "",
        )
        real_part = Symbolics.variable(Symbol(name * "ᵣ"))
        push!(variables, real_part)
        push!(averages, (i, name, i == j))
        if i == j
            values[Symbolics.unwrap(ops_av[i])] = real_part
        else
            imaginary_part = Symbolics.variable(Symbol(name * "ᵢ"))
            push!(variables, imaginary_part)
            values[Symbolics.unwrap(ops_av[i])] = real_part + im * imaginary_part
            values[Symbolics.unwrap(ops_av[j])] = real_part - im * imaginary_part
        end
    end
    return variables, averages, [complex_value(eq, values) for eq in equations]
end

"""
The expression `expr`, which may hold `im` within a real expression tree, evaluated with
complex `values` for its averages, as a `Num` or `Complex{Num}` whose real and imaginary
parts are real expressions.
"""
function complex_value(expr, values)
    x = Symbolics.unwrap(expr)
    haskey(values, x) && return values[x]
    # numbers stay numbers, such as the integer exponent of a power
    constant = SymbolicUtils.unwrap_const(x)
    constant isa Number && return constant
    # the mean-field equations write the imaginary unit as a symbol `im`
    SymbolicUtils.issym(x) && nameof(x) == :im && return im
    SymbolicUtils.iscall(x) || return Num(x)
    arguments = [complex_value(a, values) for a in SymbolicUtils.arguments(x)]
    return SymbolicUtils.operation(x)(arguments...)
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

Each average `⟨O⟩` is probed by the perturbation of the Hamiltonian that couples to it,
`i(ξ O⁺ - ξ* O)` if it is complex and `-f O` if it is real. For a mode `c`, this is the input
of input-output theory, `ċ = … + ξ`, which also drives the higher moments of `c`.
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

    forcing = input_forcing(MFeqs, averages, ops, eqs_real, raw_vars, Num.(parameters))
    forcing = Num.(first(add_iv(forcing, raw_vars, MFeqs.iv)))
    # retain `MFeqs` as the source system, such that downstream code can tell the harmonic
    # equations did not come from a second order `DifferentialEquation` in the lab frame
    # the probe of an average enters its equations, not the ansatz
    ansatz = QuestBase.harmonic_ansatz(hvars)
    ansatz_forcing = QuestBase.unforced_ansatz(ansatz, length(hvars))
    return QuestBase.HarmonicEquation(
        equations_lhs, hvars, Num.(parameters), jac, forcing, ansatz, ansatz_forcing, MFeqs
    )
end

"""
The forcing of the real mean-field equations `eqs_real` of `MFeqs` in the variables `vars`,
with `averages` and `ops` as returned by [`compute_real_equations`](@ref). Each average `⟨O⟩`
is probed by the perturbation of the Hamiltonian that couples to it: `i(ξ O⁺ - ξ* O)` for a
complex average, which drives it as `d⟨O⟩/dt = … + ξ⟨[O, O⁺]⟩`, and `-f O` for a real one.
For a mode `c` the former is the input of input-output theory, `ċ = … + ξ`. The perturbation
drives the other averages too, such as the higher moments `d⟨c c⟩/dt = … + 2ξ⟨c⟩`.
"""
function input_forcing(MFeqs, averages, ops, eqs_real, vars, parameters)
    H = MFeqs.hamiltonian
    # the probes of the averages, in the order of their variables
    probes = Num[]
    for (op_index, name, is_real) in averages
        O = ops[op_index]
        if is_real
            f = Symbolics.variable(Symbol(:f_probe_, name))
            H += -f * O
            push!(probes, f)
        else
            ξᵣ = Symbolics.variable(Symbol(:ξ_probe_, name, :_r))
            ξᵢ = Symbolics.variable(Symbol(:ξ_probe_, name, :_i))
            H += im * ((ξᵣ + im * ξᵢ) * O' - (ξᵣ - im * ξᵢ) * O)
            push!(probes, ξᵣ, ξᵢ)
        end
    end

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
    unprobed = Dict(p => 0 for p in probes)
    reproduced = map(probed_real, eqs_real) do probed_eq, eq
        return iszero(expand(QuestBase.substitute_all(probed_eq, unprobed) - eq))
    end
    all(reproduced) || error(
        "The mean-field equations, derived again with a probe on each average, differ \
        from the given ones, so the probe cannot be added to them. Please report an issue \
        with a minimal working example.",
    )
    forcing = Num[Symbolics.derivative(eq, p) for eq in probed_real, p in probes]
    outside = filter(Symbolics.get_variables(forcing)) do v
        return !any(x -> isequal(x, v), [vars; parameters])
    end
    isempty(outside) ||
        error("The probe of an average drives averages outside the mean-field equations: \
        $(join(outside, ", ")). Complete the equations with them.")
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

"""
    to_lab_frame(res::Result, op, times; index::Int, branch::Int)

The average of the operator `op` at `times` in the lab frame, `⟨op⟩(t) = (aᵣ + i aᵢ) e^{-iωt}`,
for the steady state at `index` on `branch` of `res`, with `ω` the frequency of its frame. A
real average, such as `⟨a⁺a⟩`, is constant. Requires the frame frequencies, given as
`HarmonicEquation(eqs, parameters; frequencies)`.
"""
function HarmonicSteadyState.to_lab_frame(
    res::Result, op::QField, times; index::Int, branch::Int
)
    natural = natural_variable(res, op)
    eom = source_harmonic_equation(res)
    parts = filter(hv -> isequal(hv.natural_variable, natural), eom.variables)
    ω = first(parts).ω
    known = all(Symbolics.get_variables(ω)) do v
        return any(p -> isequal(p, v), eom.parameters)
    end
    known || error(
        "The frame frequency of $op is unknown, so its average has no lab frame. Give it to \
        the harmonic equations, as `HarmonicEquation(eqs, parameters; frequencies)`.",
    )
    solution = res[index][branch]
    value(x) = ComplexF64(Symbolics.value(QuestBase.substitute_all(x, solution)))
    amplitude = sum(zip(parts, (1, im))) do (hv, unit)
        return unit * value(QuestBase.remove_brackets(hv.symbol))
    end
    return amplitude .* cis.(-real(value(ω)) .* times)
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
