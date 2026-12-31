# # [Configure a Reconstruction](@id configure-plans)
#
# A reconstruction of MRIReco.jl has a name, such as `"multiCoil"`, and settings. A form lists the settings that matter
# most. Behind it is a plan of
# [AbstractImageReconstruction.jl](https://juliaimagerecon.github.io/AbstractImageReconstruction.jl/dev/), which
# describes all steps of the reconstruction with all their parameters. This guide shows how to use the form and the
# plan, reconstruct several datasets with the same settings, save a reconstruction under a name of its own and replace
# one of its steps. MRIReco re-exports the functions for forms and plans, such as `build` and `saveForm`.
#
# The examples reconstruct simulated radial data of a phantom:

using MRIReco, MRISimulation
using ImageUtils: shepp_logan

N = 128
phantom = shepp_logan(N)
simParams = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Radial",
                              :numProfiles => 64, :numSamplingPerProfile => 2N)
acqData = simulation(phantom, simParams)
nothing #hide

# ## Finding a Reconstruction
#
# [`MRIRecoForms`](@ref) lists the reconstructions with a short description:

MRIRecoForms()

# [`MRIRecoForm`](@ref) shows the settings of one of them, with their values, limits and choices:

form = MRIRecoForm("standard")

# [`MRIReco.help`](@ref) describes a setting, or without a key all settings. The page
# [Reconstructions](@ref reconstructions) has this description of all reconstructions:

MRIReco.help("standard", :weighting)

# ## Setting Values by Name
#
# `reconstruct(name, acqData; kwargs...)` takes the settings as keywords. A choice, such as the solver, is given by its
# name, and its options are keywords as well:

image = reconstruct("standard", acqData; reconSize = (N, N), solver = "CGNR", iterations = 10, penalties = [L2(1e-3)])
size(image)

# The form can also be filled in first. The REPL completes the settings after `form.` and the tab key:

form.reconSize = (N, N)
form.solver = "CGNR"
form.iterations = 10
form.penalties = [L2(1e-3)]
reconstruct(build(form), acqData) ≈ image

# A wrong value gives an error that names the setting:

try
    form.iterations = 0
catch err
    showerror(stdout, err)
end

# ## Reusing a Reconstruction
#
# `build` turns the form into a reconstruction algorithm, which can be applied to several datasets with the same
# settings:

algo = build(form)
image1 = reconstruct(algo, acqData)
image2 = reconstruct(algo, simulation(0.5 .* phantom, simParams))
nothing #hide

# ## Setting All Parameters
#
# `RecoPlan(form)` is the plan of a form, and [`MRIRecoPlan`](@ref) returns the plan of a name. It shows the steps of
# the reconstruction and their parameters, including those that are not set. A plan takes objects instead of names,
# here the options of the solver as `CGNRSpec`:

plan = MRIRecoPlan("standard"; reconSize = (N, N), solver = CGNRSpec(; iterations = 10), penalties = [L2(1e-3)])

# Parameters can also be set directly in a step of the plan:

plan.solverParams.solver.iterations = 20
image3 = reconstruct(build(plan), acqData)
nothing #hide

# ## Saving a Reconstruction
#
# A reconstruction with other values can be saved under a name of its own. `saveForm` writes the form together with its
# plan to a TOML file:

form = MRIRecoForm("standard"; solver = "CGNR", iterations = 10, penalties = [L2(1e-3)], weighting = "uniform")
dir = mktempdir()
saveForm(joinpath(dir, "uniform.toml"), form, MRI())

# `addplans!` with the modality [`MRI`](@ref) adds the folder to those in which reconstructions are looked up. Keywords
# replace the saved values:

addplans!(MRI(), dir)
uniform = reconstruct("uniform", acqData; reconSize = (N, N))
uniform20 = reconstruct("uniform", acqData; reconSize = (N, N), iterations = 20)
nothing #hide

# Added folders are searched first, the last one added first, and stay added until Julia is restarted, so a file
# there can also replace a built-in reconstruction. The path of the file works without `addplans!`. Operators of your
# own, for example in `sparseTrafo`, can't be saved: save the form without them and set them after loading it. Data types
# from another module are saved and loaded after `addmodule!(MRI(), module)` with that module.
#
# ## Replacing a Step
#
# The steps of a plan are what AbstractImageReconstruction.jl calls parameters: callable objects that each carry out
# one step of the reconstruction, as its documentation describes under
# [Interface](https://juliaimagerecon.github.io/AbstractImageReconstruction.jl/dev/generated/example/1_interface/).
# `reconstruct` takes an object for a step under the name that the plan shows. This is the uniform weighting from above
# as an object:

settings = (reconSize = (N, N), solver = "CGNR", iterations = 10, penalties = [L2(1e-3)])
image4 = reconstruct("standard", acqData; settings..., weightingParams = UniformWeightingParameters())
isapprox(image4, uniform; rtol = 1e-6)

# ## Implementing a Step of Your Own
#
# A weighting of the iterative reconstruction types is a subtype of [`AbstractMRIRecoWeightingParameters`](@ref),
# defined with `@parameter`, with a method `(weighting::MyWeighting)(acqData, reconSize)` for the data and the image
# size of the running reconstruction. The method returns one vector per contrast with one weight per sample, the same
# for all coils, in the form that [`samplingDensity`](@ref) returns: complex `Vector`s in the precision of the data,
# `Complex{T}` for an `AcquisitionData{T}`; the reconstruction moves them to its array type. The reconstruction weights
# the encoding operator and the data with them, so the weights take the place of the square roots of the density
# compensation factors, not of the factors themselves, see [Density Compensation](@ref). Their scale matters as well:
# with the default `normalizeReg`, weights `c` times larger scale the data term by `c^2` relative to the
# regularization.
#
# The following weighting has one field: with `exponent = 1`, the default, it returns the weights of
# `DensityWeightingParameters`, with `exponent = 0` the constant weight of `UniformWeightingParameters`, and with a
# value in between it applies the density compensation only in part, with weights between those of the two:

@parameter struct PartialDensityWeightingParameters <: AbstractMRIRecoWeightingParameters
    exponent::Float64 = 1.0
end

function (weighting::PartialDensityWeightingParameters)(acqData::AcquisitionData{T}, reconSize::NTuple) where {T}
    exponent = T(weighting.exponent)
    uniformWeight = T(1 / sqrt(prod(reconSize)))
    return map(samplingDensity(acqData, reconSize)) do densityWeights
        uniformWeight^(1 - exponent) .* densityWeights .^ exponent
    end
end

# With the default, the reconstruction computes the same image as with the density weighting above:

density = reconstruct("standard", acqData; settings..., weightingParams = PartialDensityWeightingParameters())
density ≈ image

# With another exponent, the image differs:

partial = reconstruct("standard", acqData; settings...,
                      weightingParams = PartialDensityWeightingParameters(exponent = 0.5))
partial ≈ image

# For weights that are fixed numbers, `weighting = "custom"` with the setting `weights` is enough; a type computes them
# for the data that the reconstruction is applied to. A plan with the type can be saved and loaded like the form above,
# for a type that a script defines, after `addmodule!(MRI(), Main)`.
#
# The penalties take objects of your own without a new type: an operator in `Transformed`, see
# [Use a Custom Sparsifying Transform](@ref custom-transform), and a denoiser in `PlugAndPlay`, see
# [Use a Plug-and-Play Prior](@ref plug-and-play).
