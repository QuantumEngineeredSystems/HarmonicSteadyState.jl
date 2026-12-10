module QuantumCumulantsExt

using QuantumCumulants: QuantumCumulants, average, MeanfieldEquations
using Symbolics: Symbolics, parse_expr_to_symbolic, Num, expand
using HarmonicSteadyState: HarmonicSteadyState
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
function get_filtered_equations(eqs::MeanfieldEquations)
    equations = getfield.(eqs.equations, :rhs)

    ops = getfield.(eqs.operator_equations, :lhs)
    conjugate_pairs = find_conjugate_pairs(ops)
    pairs = filter(pair -> !isequal(pair...), conjugate_pairs)

    deleteat!(equations, last.(pairs))
    return equations
end

function replace_to_reals(eqs::Vector{String}, ops_av::Vector{String}, conjugate_pairs)
    f(i) = isodd(i) ? "+" : "-" # ⟨a⟩ = aᵣ + i aᵢ
    replacements = Pair{String,String}[]
    variables = String[]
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

    return variables, replace.(eqs, replacements...)
end

function convert_to_symbolics(equations, ops_av, conjugate_pairs)
    eqs_str = string.(equations)
    ops_str = string.(ops_av)

    vars, eqs_re = replace_to_reals(eqs_str, ops_str, conjugate_pairs)
    eqs_expr = Meta.parse.(eqs_re)
    vars_expr = Meta.parse.(vars)
    eqs_symbolic = [parse_expr_to_symbolic(eq, @__MODULE__) for eq in eqs_expr]
    vars_symbolic = [parse_expr_to_symbolic(v, @__MODULE__) for v in vars_expr]
    return vars_symbolic, eqs_symbolic
end

function compute_real_equations(eqs::MeanfieldEquations)
    ops = union(eqs.operators, [c' for c in eqs.operators])
    ops_av = average.(ops)
    conjugate_pairs = find_conjugate_pairs(ops)

    equations = get_filtered_equations(eqs)
    vars, eqs_complex = convert_to_symbolics(equations, ops_av, conjugate_pairs)

    eqs_complex = expand.(eqs_complex)
    eqs_real = Num[]
    foreach(eqs_complex) do eq
        eq_re = real(eq) # the factor of √(2) is needed to have Q to C limit.
        eq_im = imag(eq)
        iszero(eq_re) || push!(eqs_real, eq_re)
        return iszero(eq_im) || push!(eqs_real, eq_im)
    end
    return eqs_real, Num.(vars)
end # TODO: test if order of vars and eqs is correct

function add_iv(eqs, vars, iv)
    var_new = map(vars) do var
        return QuestBase.declare_variable(string(var), iv)
    end
    subs = Dict(zip(vars, var_new))
    eqs_new = QuestBase.substitute_all(eqs, subs)
    return eqs_new, var_new
end

function HarmonicSteadyState.HomotopyContinuationProblem(
    MFeqs::MeanfieldEquations, parameters, swept, fixed
)
    # through the harmonic equations, so the problem retains the quadratures of the averages
    return HarmonicSteadyState.HomotopyContinuationProblem(
        QuestBase.HarmonicEquation(MFeqs, parameters),
        OrderedDict(swept),
        OrderedDict(fixed),
    )
end

function QuestBase.HarmonicEquation(MFeqs::MeanfieldEquations, parameters)
    equations_lhs, vars = compute_real_equations(MFeqs)
    @assert length(equations_lhs) == length(vars) "After conversion to real equations, the number of equations and variables are not the same. Please report an issue with a minimal working example."
    # equations_lhs, vars = reparse_with_iv(equations_lhs, vars, MFeqs.iv)
    equations_lhs, vars = add_iv(equations_lhs, vars, MFeqs.iv)

    eqs_jac, vars_jac = QuestBase.remove_brackets(equations_lhs, vars)
    jac = HarmonicSteadyState.get_Jacobian(eqs_jac, vars_jac)

    # ⟨a⟩ = aᵣ + i aᵢ is a quadrature pair in the frame of the equations; a real average,
    # such as ⟨a⁺a⟩, is a zero harmonic
    names = string.(QuestBase.var_name.(vars))
    hvars = map(vars, names) do var, name
        real_part = last(name) == 'ᵣ'
        partner = findfirst(==(chop(name) * (real_part ? "ᵢ" : "ᵣ")), names)
        kind = if isnothing(partner)
            QuestBase.ZeroHarmonic
        else
            real_part ? QuestBase.CosineQuadrature : QuestBase.SineQuadrature
        end
        natural = real_part || isnothing(partner) ? var : vars[partner]
        return QuestBase.HarmonicVariable(Num(var), "", kind, Num(0), Num(natural))
    end

    equations_lhs = map(enumerate(vars)) do (idx, var)
        dvar = QuestBase.d(var, MFeqs.iv)
        return dvar ~ equations_lhs[idx] # derivatives on the left, as in HarmonicBalance
    end

    # retain `MFeqs` as the source system, such that downstream code can tell the harmonic
    # equations did not come from a second order `DifferentialEquation` in the lab frame
    return QuestBase.HarmonicEquation(equations_lhs, hvars, Num.(parameters), jac, MFeqs)
end

end
