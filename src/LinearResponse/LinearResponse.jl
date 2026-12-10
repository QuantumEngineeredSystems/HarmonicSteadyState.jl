module LinearResponse

using DocStringExtensions: TYPEDSIGNATURES, TYPEDEF

using Symbolics: Symbolics, Num
using LinearAlgebra: LinearAlgebra, eigen

using HarmonicSteadyState:
    HarmonicSteadyState,
    Result,
    get_variable_solutions,
    _get_mask,
    swept_parameters,
    stability_spectrum,
    eigenmodes,
    FirstOrderSpectrum,
    SecondOrderSpectrum

using QuestBase:
    QuestBase,
    HarmonicVariable,
    remove_brackets,
    CosineQuadrature,
    SineQuadrature,
    ZeroHarmonic,
    Unassigned

include("response.jl")
include("susceptibility.jl")

export eigenvalues,
    eigenvectors,
    ResponseFrame,
    HarmonicFrame,
    LabFrame,
    get_susceptibility,
    get_noise_spectrum

end
