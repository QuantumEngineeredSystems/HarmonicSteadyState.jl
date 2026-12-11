using OrdinaryDiffEqTsit5: ODEProblem, solve, ODESolution

# Accept both the time-dependent harmonic symbols and the bracket-free symbols
# returned by get_single_solution, preserving the equation's variable order.
function initial_values(eom::HarmonicEquation, values)
    return map(zip(get_variables(eom), declare_variables(eom))) do (variable, bare)
        haskey(values, variable) && return values[variable]
        haskey(values, bare) && return values[bare]
        return throw(ArgumentError("No initial value for $bare; pass it or set `u0`."))
    end
end

"""
    $(TYPEDSIGNATURES)

Creates an ODEProblem object used by OrdinaryDiffEqTsit5.jl from the equations in `eom` to simulate time-evolution within `timespan`.
`fixed_parameters` must be a dictionary mapping parameters+variables to numbers (possible to use a solution index, e.g. solutions[x][y] for branch y of solution x).
The right-hand side is compiled once; each evaluation only computes numerical sweep values.
If `u0` is specified, it is used as an initial condition; otherwise state values are read in
harmonic-variable order from `fixed_parameters`. Both harmonic symbols and the bracket-free
symbols returned by `get_single_solution` are accepted.

Harmonic equations that keep higher slow-time derivatives of a variable, such as `ü` of an
unrotated second-order variable, are lowered to first order: the state holds each variable
followed by its derivatives below its order, which start at zero unless `u0` gives them.
"""
function OrdinaryDiffEqTsit5.ODEProblem(
    eom::HarmonicEquation,
    fixed_parameters;
    sweep::AdiabaticSweep=AdiabaticSweep(),
    u0::Vector=[],
    timespan::Tuple,
    perturb_initial=0.0,
    kwargs...,
)
    if !is_rearranged(eom) # check if time-derivatives of the variable are on the right hand side
        eom = rearrange_standard(eom)
    end

    vars = get_variables(eom)
    fixed = filter_duplicate_parameters(sweep, Dict(fixed_parameters))
    # State values initialize the trajectory; they must not freeze its variables.
    for variable in vcat(vars, declare_variables(eom))
        delete!(fixed, variable)
    end
    time = only(get_independent_variables(eom))
    # the derivatives below the order of each variable are states of their own
    orders = [max(n, 1) for n in values(QuestBase.derivative_orders(eom))]
    lower = [
        (u, k, Symbolics.variable(Symbol(var_name(u), "ˍT", k))) for
        (u, p) in zip(vars, orders) for k in 1:(p - 1)
    ]
    states = vcat(vars, last.(lower))
    derivatives = Dict{Num,Num}(d(u, time, k) => s for (u, k, s) in lower)
    highest = substitute_all(Num.(getfield.(eom.equations, :lhs)), derivatives)
    # the `k`-th derivative of `u` changes at the rate of the next, the highest by its equation
    rate(i, k) = k + 1 == orders[i] ? highest[i] : derivatives[d(vars[i], time, k + 1)]
    rates = vcat(
        Num[rate(i, 0) for i in eachindex(vars)],
        Num[rate(findfirst(isequal(u), vars), k) for (u, k, _) in lower],
    )
    rhs = real.(substitute_all(rates, fixed))
    parameters = collect(keys(sweep))
    functions = Tuple(sweep[parameter] for parameter in parameters)
    _, compiled! = Symbolics.build_function(
        rhs, states, parameters, time; expression=Val(false)
    )

    function f!(du, u, p, T)
        values = map(functions) do function_at_time
            return function_at_time(T)
        end
        compiled!(du, u, values, T)
        return nothing
    end

    initial = if isempty(u0)
        vcat(
            real.(initial_values(eom, fixed_parameters)) * (1 - perturb_initial),
            zeros(length(lower)),
        )
    else
        length(u0) == length(states) || throw(
            ArgumentError(
                "`u0` has $(length(u0)) values, but the state $(join(states, ", ")) has \
                $(length(states)).",
            ),
        )
        u0
    end

    return ODEProblem(f!, initial, timespan; kwargs...)
end

function HarmonicSteadyState.transform_solutions(
    soln::ODESolution, f::String, harm_eq::HarmonicEquation
)
    return transform_solutions(soln.u, f, harm_eq)
end
function HarmonicSteadyState.transform_solutions(
    s::ODESolution, funcs::Vector{String}, harm_eq::HarmonicEquation
)
    return [transform_solutions(s, f, harm_eq) for f in funcs]
end
