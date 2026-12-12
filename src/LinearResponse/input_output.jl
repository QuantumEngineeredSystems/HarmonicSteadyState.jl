"""
Make a matrix that transforms the Jacobian to the dynamical matrix.

# Arguments
- `N::Int`: Size of system

# Returns
- `S, Sinv`: transformation matrices
"""
function make_S(N::Int)
    @assert iseven(N)
    k = N ÷ 2
    S_block = [1 im; 1 -im] / √(2)
    Sinv_block = [1 1; -im im] / √(2)

    S = kron(I(k), S_block)
    Sinv = kron(I(k), Sinv_block)
    return S, Sinv
end

"""
$(TYPEDSIGNATURES)

Compute the response matrix or susceptibility to a probe in the rotating frame. Observables
like forward_transmission response spectrum, i.e, how much of an input signal applied at port 1 emerges at port 2, can be computed using the susceptibility.

# Arguments
- `result::Result`: Result object containing the system's solutions
- `op_index::Int`: Index of operator in mean field equations to evaluate response for
- `Ω_range`: Range of frequencies to evaluate
- `branch::Int`: Branch number to analyze
- `class="stable"`: Class of solutions to evaluate response for

# Returns
- `χ`: Complex response matrix where rows correspond to frequencies and columns to solutions

# Example
```julia
Ω_range = range(-0.2, 0.2, 500)

χ = get_susceptibility(result, 1#=variable=#, Ω_range, 3 #=branch=#);

κ_ext = 0.05
S21 = 1 .- χ*κ_ext/2
S21_log = 20 .* log10.(abs.(S21)) # expressed in dB
```
"""
function get_susceptibility(
    result::HarmonicSteadyState.Result, op_index::Int, Ω_range, branch::Int; class="stable"
)
    vars = result.problem.variables
    S, Sinv = make_S(length(vars))

    inclass = get_class(result, branch, class)
    !any(inclass) && error("Cannot generate a spectrum - no $class solutions!")

    inds = findall(inclass)

    χ = Matrix{ComplexF64}(undef, length(Ω_range), length(inds))

    spectrum = stability_spectrum(result)
    for (i, index) in enumerate(inds)
        sol = get_variable_solutions(result; branch, index)
        susceptibility!(view(χ, :, i), spectrum, sol, op_index, Ω_range, S, Sinv)
    end
    return χ
end

"""
$(TYPEDSIGNATURES)

Fill `χ` with the susceptibility of the variable `op_index` at the steady state `sol`, for each
frequency in `Ω_range`. The probe enters the slow flow additively, `u̇ = J u + ξ`, so with
`D = S J S⁻¹` the dynamical matrix, `χ(Ω) = [(iΩ - D)⁻¹]_{ii}`.
"""
function susceptibility!(χ, spectrum::FirstOrderSpectrum, sol, op_index, Ω_range, S, Sinv)
    jac = spectrum.jacobian(sol)

    D = S * jac * Sinv

    eig = eigen(D)

    # Pre-compute the matrix decomposition
    V = eig.vectors
    Vinv = inv(V)
    λ = eig.values

    # Extract only the needed element from the matrix multiplication
    # χ_ij = -sum_k V[i,k] * (1/(λ[k] - im*Ω)) * Vinv[k,j]
    for (j, Ω_val) in enumerate(Ω_range)
        χ_val = zero(ComplexF64)
        for k in eachindex(λ)
            χ_val += V[op_index, k] * (1 / (λ[k] - im * Ω_val)) * Vinv[k, op_index]
        end
        @inbounds χ[j] = -χ_val
    end
    return χ
end

"""
$(TYPEDSIGNATURES)

The same for harmonic equations that keep the second slow-time derivatives,
`J₂ ü + J₁ u̇ + G(u) = 0`. The probe enters as the force `J₁ ξ`, which is how it enters the
slow flow, so that `χ(Ω) = [S M(iΩ)⁻¹ J₁ S⁻¹]_{ii}` with `M(s) = s² J₂ + s J₁ + J₀`.
This reduces to the first-order susceptibility when `J₂ = 0`. With `J₂ ≠ 0` the probe is
thus defined on the slow flow, not as a force added to the natural equations of motion.
"""
function susceptibility!(χ, spectrum::SecondOrderSpectrum, sol, op_index, Ω_range, S, Sinv)
    J1 = spectrum.J1(sol)
    J2 = spectrum.J2(sol)
    J0 = spectrum.J0(sol)
    n = size(J0, 1)
    rhs = ComplexF64[(J1 * Sinv)[i, op_index] for i in 1:n]
    s_row = ComplexF64[S[op_index, i] for i in 1:n]
    M_buf = Matrix{ComplexF64}(undef, n, n)
    r_buf = Vector{ComplexF64}(undef, n)
    for (j, Ω_val) in enumerate(Ω_range)
        s = im * ComplexF64(Ω_val)
        s2 = s * s
        @inbounds for k in eachindex(M_buf, J0, J1, J2)
            M_buf[k] = s2 * J2[k] + s * J1[k] + J0[k]
        end
        copyto!(r_buf, rhs)
        ldiv!(lu!(M_buf; check=false), r_buf)
        acc = zero(ComplexF64)
        @inbounds for i in 1:n
            acc += s_row[i] * r_buf[i]
        end
        @inbounds χ[j] = acc
    end
    return χ
end

"""
$(TYPEDSIGNATURES)

Compute the response matrix or susceptibility to a probe in the rotating frame. Observables
like forward_transmission response spectrum, i.e, how much of an input signal applied at port 1 emerges at port 2, can be computed using the susceptibility. Colloquially known as S21 parameter in microwave engineering.
The amplitude and phase of S21 tell you how much signal is transmitted and with what delay
or phase shift:
- If S21 ≈ 1 (or 0 dB), the system transmits all power from input to output.
- If S21 ≈ 0 (or very negative dB), very little signal is transmitted.

# Arguments
- `result::Result`: Result object containing the system's solutions
- `op_index::Int`: Index of operator in mean field equations to evaluate response for
- `Ω_range`: Range of frequencies to evaluate
- `branch::Int`: Branch number to analyze
- `class="stable"`: Class of solutions to evaluate response for

# Returns
- `χ`: Complex response matrix where rows correspond to frequencies and columns to solutions

# Example
```julia
Ω_range = range(-0.2, 0.2, 500)
external_damping=0.05

S21 = get_forward_transmission_response(
        result, 1 #=variable=#, Ω_range, 3 #=branch=#; external_damping);

S21_log = 20 .* log10.(abs.(S21)) # expressed in dB
```
"""
function get_forward_transmission_response(
    result::HarmonicSteadyState.Result,
    op_index::Int,
    Ω_range,
    branch::Int,
    external_damping;
    class="stable",
)
    χ = get_susceptibility(result, op_index, Ω_range, branch; class)
    S21 = 1 .- χ * external_damping / 2
    return S21
end

# """
# Construct compiled function for the dynamical matrix of the system.

# # Arguments
# - `eqs::MeanfieldEquations`: Mean field equations of the system
# - `problem::HarmonicSteadyState.HomotopyContinuationProblem`: HomotopyContinuationProblem of the system

# # Returns
# - `Dnum`: Compiled function to calculate dynamical matrix of the system

# """
# function make_D(eqs::HarmonicEquation, varied, fixed)
#     jac = eqs.jacobian

#     variables = QuestBase.remove_brackets(Symbolics.get_variables(eqs))
#     S, Sinv = make_S(length(variables))
#     Duv = expand.(S * jac * Sinv)

#     subs = Num[variables..., keys(Dict(varied))...]
#     Dtemp = Symbolics.substitute.(Duv, Ref(Dict(fixed)))
#     jacfunc = Symbolics.build_function(Dtemp, subs; expression=Val(false))
#     jacfunc = jacfunc isa Tuple ? jacfunc[1] : jacfunc

#     return HarmonicSteadyState.JacobianFunction(ComplexF64)(jacfunc)
# end
