# The registry of the modality MRI, plans and reconstruction by name

const DEFAULT_PLANS_PATH = @path joinpath(@__DIR__, "..", "..", "reconstructions")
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

# not exported: a common name, called as `MRIReco.help`
@compat public help
"""
    MRIReco.help(name)
    MRIReco.help(name, setting)
    MRIReco.help(form, setting)

A description of all settings of the form `name` with their values, limits and choices, or of one `setting`:
`help(MRI(), name, setting)` of AbstractImageReconstruction.jl. The names are those in [`MRIRecoForms`](@ref). A `form` can
stand for its name.

# Example

```julia
MRIReco.help("multiCoil", :solver)
```
"""
help(name::AbstractString, setting...) = AbstractImageReconstruction.help(MRI(), name, setting...)
help(form::RecoForm, setting...) = AbstractImageReconstruction.help(form, setting...)

export reconstruct
"""
    reconstruct(name::AbstractString, acqData::AcquisitionData; cache = true, kwargs...)

Reconstruct `acqData` with the form or plan `name` of the modality [`MRI`](@ref), with the settings `kwargs`:
`reconstruct(MRI(), name, acqData; cache, kwargs...)` of AbstractImageReconstruction.jl. `name` is one of the names in
[`MRIRecoForms`](@ref), a plan of your own or the path of a plan file, see [`MRIRecoPlan`](@ref). [`MRIReco.help`](@ref)
describes the settings.

# Examples
```julia
Ireco = reconstruct("standard", acqData; solver = "CGNR", penalties = [L2(1e-3)], iterations = 10)
```
"""
AbstractImageReconstruction.reconstruct(name::AbstractString, acqData::AcquisitionData; kwargs...) =
  reconstruct(MRI(), name, acqData; kwargs...)

# The version of the parameters in plan files, raised when a saved type or property is renamed or removed
AbstractImageReconstruction.planversion(::AbstractMRIModality) = v"0.1"
