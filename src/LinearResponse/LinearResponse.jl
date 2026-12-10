module LinearResponse

using DocStringExtensions: TYPEDSIGNATURES, TYPEDEF

using Symbolics: Symbolics, Num

using HarmonicSteadyState:
    HarmonicSteadyState,
    Result,
    get_variable_solutions,
    _get_mask,
    swept_parameters,
    stability_spectrum,
    eigenmodes

using QuestBase:
    QuestBase,
    HarmonicVariable,
    remove_brackets,
    CosineQuadrature,
    SineQuadrature,
    ZeroHarmonic,
    LimitCycleFrequency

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
