module HC_wrapper
using QuestBase: var_name, HarmonicEquation

using Symbolics: Num, expand_derivatives, get_variables
using Symbolics.SymbolicUtils: isterm
using LinearAlgebra: LinearAlgebra

using QuestBase: remove_brackets

using HomotopyContinuation: HomotopyContinuation
const HC = HomotopyContinuation

"Create an HC Expression variable named `s` in the active namespace."
_hc_var(s::Symbol)::HC.Expression = only(@eval HC.@var $s)

"Converts a Num into an HC Expression variable in the active namespace."
function Num_to_Variable(x::Num)
    name = isterm(x.val) ? string(x.val.f) : string(var_name(x))
    return _hc_var(Symbol(name))
end

"Converts a Num dictionary into an HC Expression dictionary."
function Num_to_Variable(dict::Dict{Num,T}) where {T<:Number}
    return Dict{HC.Expression,T}(Num_to_Variable(key) => dict[key] for key in keys(dict))
end # for the parameter assignments

"Parse symbolic expressions as the Expression type in HomotopyContinuation."
function parse_equations(eqs)
    parsed_strings = [Meta.parse(s) for s in string.(eqs)]
    return HC.Expression[HC.Expression(eval(symbol)) for symbol in parsed_strings]
end

function HomotopyContinuation.System(eom::HarmonicEquation)
    eqs = expand_derivatives.(remove_brackets(eom))
    vars = get_variables(eom)
    pars = eom.parameters
    return HC.System(eqs, vars, pars)
end
function HomotopyContinuation.System(eqs, vars, pars)
    conv_vars = HC.Expression[Num_to_Variable(v) for v in vars]
    conv_para = HC.Expression[Num_to_Variable(p) for p in pars]
    return HC.System(parse_equations(eqs); variables=conv_vars, parameters=conv_para)
end

end
