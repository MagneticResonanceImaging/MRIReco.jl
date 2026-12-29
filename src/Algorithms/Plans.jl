# Plan files: the registry of the modality MRI, plans and reconstruction by name, and the values of plan files that
# AbstractImageReconstruction.jl does not write itself

const DEFAULT_PLANS_PATH = @path joinpath(@__DIR__, "..", "..", "reco_plans")
const PLANS = PlanRegistry(modules = [MRIReco, MRIOperators, RegularizedLeastSquares, TomographicProblems])
AbstractImageReconstruction.registry(::MRI) = PLANS

export MRIRecoPlan, MRIRecoPlans, MRIRecoForm, MRIRecoForms
"""
    MRIRecoPlan(name; kwargs...) -> RecoPlan

The plan `name` of the modality [`MRI`](@ref) with the parameters `kwargs` set: `RecoPlan(MRI(), name; kwargs...)` of
AbstractImageReconstruction.jl. `name` is the name of a reconstruction type of MRIReco such as `"multiCoil"`, of a plan
in a folder added with `addplans!(MRI(), folder)`, or the path of a plan file. `build(plan)` gives the algorithm.
"""
MRIRecoPlan(name::AbstractString; kwargs...) = RecoPlan(MRI(), name; kwargs...)

"""
    MRIRecoPlans() -> Vector{String}

The names of the plans of the modality [`MRI`](@ref) for [`MRIRecoPlan`](@ref) and `reconstruct`: `RecoPlans(MRI())` of
AbstractImageReconstruction.jl.
"""
MRIRecoPlans() = RecoPlans(MRI())

"""
    MRIRecoForm(name; kwargs...) -> RecoForm

The form `name` of the modality [`MRI`](@ref) with the settings `kwargs`: `RecoForm(MRI(), name; kwargs...)` of
AbstractImageReconstruction.jl. `name` is one of the names in [`MRIRecoForms`](@ref) or the path of a file with a form.
"""
MRIRecoForm(name::AbstractString; kwargs...) = RecoForm(MRI(), name; kwargs...)

"""
    MRIRecoForms()

The forms of the modality [`MRI`](@ref) with their names, labels and help texts: `RecoForms(MRI())` of
AbstractImageReconstruction.jl.
"""
MRIRecoForms() = RecoForms(MRI())

export reconstruct
"""
    reconstruct(name::AbstractString, acqData::AcquisitionData; cache = false, kwargs...)

Reconstruct `acqData` with the plan `name` of the modality [`MRI`](@ref), with the parameters `kwargs`:
`reconstruct(MRI(), name, acqData; cache, kwargs...)` of AbstractImageReconstruction.jl. `name` is the name of a plan
or the path of a plan file, see [`MRIRecoPlan`](@ref).

# Examples
```julia
Ireco = reconstruct("standard", acqData; solver = CGNR, penalties = [L2(1e-3)], iterations = 10)
```
"""
AbstractImageReconstruction.reconstruct(name::AbstractString, acqData::AcquisitionData; kwargs...) =
  reconstruct(MRI(), name, acqData; kwargs...)

# The version of the parameters in plan files, raised when a saved type or property is renamed or removed
AbstractImageReconstruction.planversion(::AbstractMRIModality) = v"0.1"

# The normalizations of RegularizedLeastSquares that the solver parameters offer. Penalties and constraints are those of
# TomographicProblems, written by its extension for AbstractImageReconstruction. Operators, transforms and other values
# of your own need your own `lower` and `lift`.
for T in (NoNormalization, MeasurementBasedNormalization, SystemMatrixBasedNormalization)
  @eval StructUtils.lower(::AbstractMRIModality, ::$T) = Dict{String, Any}()
  @eval StructUtils.lift(::AbstractMRIModality, ::Type{$T}, source::AbstractDict) = $T(), source
end
