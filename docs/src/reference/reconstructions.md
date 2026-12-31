# [Reconstructions](@id reconstructions)

This page describes the reconstructions of MRIReco.jl with all settings of their forms. The settings are keywords of [`reconstruct`](@ref). The calls on this page use simulated data of a phantom, with two echoes and four coils:

```@example reconstructions
using MRIReco, MRISimulation
using ImageUtils: shepp_logan

N = 64
senseMaps = birdcageSensitivity(N, 4, 1.5)
params = Dict{Symbol, Any}(:trajName => "Radial", :numProfiles => 50, :numSamplingPerProfile => 2N, :senseMaps => senseMaps,
                           :T_echo => [2e-2, 4e-2], :seqName => "ME", :refocusingAngles => Float64[pi, pi],
                           :r2map => 20.0 * ones(N, N))
acqData = simulation(shepp_logan(N), params)
nothing # hide
```

| Name | Reconstructed together | Use it for |
|:-----|:-----------------------|:-----------|
| [`"direct"`](@ref reco-direct) | one coil, one echo | fully sampled data |
| [`"standard"`](@ref reco-standard) | one coil, one echo | undersampled data of one coil |
| [`"multiEcho"`](@ref reco-multi-echo) | one coil, all echoes | undersampled echoes of one coil |
| [`"multiCoil"`](@ref reco-multi-coil) | all coils, one echo | undersampled data of several coils |
| [`"multiCoilMultiEcho"`](@ref reco-multi-coil-multi-echo) | all coils, all echoes | undersampled echoes of several coils |
| [`"multiCoilMultiEchoSubspace"`](@ref reco-subspace) | all coils, all echoes | many echoes that follow a few temporal curves |

Slices and repetitions are always reconstructed separately. The result is a `Tomogram` with the dimensions x, y, z, echo, coil and repetition, see [Data Model](@ref data-model).

## Giving Values

In the descriptions, the first line of a setting is its key with the value it has if it is not set, followed by its name and limits. The common kinds of values are given like this:

| Value | Example |
|:------|:--------|
| a number | `iterations = 20` |
| the size of the image | `reconSize = (256, 256)` |
| a list | `penalties = [L2(0.1)]` |
| yes or no | `enforceReal = true` |
| a choice | the name in quotation marks, `solver = "CGNR"`. The settings of the choice are keywords too: `solver = "FISTA", restart = "gradient"` |

`nothing` means that the value comes from the data or is computed. The following settings take arrays or objects, also of your own types. The arrays have the precision of the data:

| Setting | Values |
|:--------|:-------|
| `senseMaps` | a complex array with the dimensions x, y, z or slice, and coil, as [`espirit`](@ref) returns it for `AcquisitionData` |
| `noiseData` | a complex matrix of samples and coils, see [Noise Decorrelation](@ref) |
| `correctionMap` | a complex array on the grid of the image, see [Correct Off-Resonance](@ref correct-off-resonance) |
| `basis` | a complex matrix with one row per echo and one column per basis curve |
| `penalties` | `L2(λ)`, `L1(λ)`, `TV(λ; dims = (:x, :y))` and other penalties of [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl). The larger `λ`, the stronger the penalty. The dimensions of an image are `:x`, `:y`, for 3D data `:z`, and `:echo` for the reconstructions of all echoes |
| `sparseTrafo` | `"Wavelet"`, or an operator or function of your own, for the first penalty, or a list with one entry per penalty and `""` for a penalty without a transform, see [Use a Custom Sparsifying Transform](@ref custom-transform) |
| `solver` | the name of a solver, or its options, such as `FISTASpec(; iterations = 50)` |
| `weights` | one complex vector per echo with one weight per sample, as [`samplingDensity`](@ref) returns them |
| `scheduler` | `:serial`, `:dynamic`, `:static`, `:greedy` or a scheduler of [OhMyThreads.jl](https://juliafolds2.github.io/OhMyThreads.jl/stable/), see [Parallel Execution](@ref parallel-execution) |
| `arrayType` | the array type of a GPU package, such as `CuArray`, see [Run a Reconstruction on the GPU](@ref gpu-reconstruction) |

A wrong value gives an error that says what the setting takes, and a name that the reconstruction does not have is skipped with a warning. A form contains the common settings. The steps of the plan behind the form can also be replaced by objects, such as encoding operators of your own with `encodingParams = CustomEncodingParameters(; encodingOps)`, see [`CustomEncodingParameters`](@ref). [Configure a Reconstruction](@ref configure-plans) shows how to use forms and plans. The descriptions below are those of [`MRIReco.help`](@ref).

## [`"direct"`](@id reco-direct)

The adjoint of the encoding is applied to the density-compensated data. For Cartesian data, this is the inverse FFT, and for non-Cartesian data the gridding reconstruction. The result has one image per coil:

```@example reconstructions
image = reconstruct("direct", acqData; reconSize = (N, N))
size(image)
```

Examples: [Getting Started](@ref), [Direct Reconstruction](@ref direct-reconstruction).

```@example reconstructions
MRIReco.help("direct")
```

## [`"standard"`](@id reco-standard)

The image of each coil and echo is the solution of a least-squares problem with penalties, which describe what is known about the image. `"CGNR"` is fast with an `L2` penalty, and `"ADMM"`, the default, takes several penalties of any kind:

```@example reconstructions
image = reconstruct("standard", acqData; reconSize = (N, N), solver = "CGNR", iterations = 10, penalties = [L2(1e-3)])
image = reconstruct("standard", acqData; reconSize = (N, N), penalties = [L1(0.01)], sparseTrafo = "Wavelet")
nothing # hide
```

Example: [Iterative Reconstruction](@ref iterative-reconstruction). Theory: [Reconstruction as an Inverse Problem](@ref inverse-problem), [Signal Model and Encoding Operators](@ref signal-model).

```@example reconstructions
MRIReco.help("standard")
```

## [`"multiEcho"`](@id reco-multi-echo)

The images of all echoes of a coil are solved for together, so that a penalty can use what the echoes have in common, such as `LLR` or `TV` along `:echo`:

```@example reconstructions
image = reconstruct("multiEcho", acqData; reconSize = (N, N), solver = "POGM", normalizeReg = "measurement",
                    penalties = [LLR(0.1; block = (x = 8, y = 8))])
nothing # hide
```

Example: [Multi-Echo Reconstruction](@ref multiecho-reconstruction). The settings are those of `"standard"`.

## [`"multiCoil"`](@id reco-multi-coil)

One image per echo is reconstructed from the data of all coils with their sensitivities, known as SENSE:

```@example reconstructions
image = reconstruct("multiCoil", acqData; reconSize = (N, N), senseMaps, solver = "CGNR", iterations = 10,
                    penalties = [L2(1e-3)])
size(image)
```

Example: [Multi-Coil Reconstruction](@ref multicoil-reconstruction). These settings are added to those of `"standard"`:

```@example reconstructions
for key in (:senseMaps, :noiseData) # hide
  show(stdout, MIME"text/plain"(), MRIReco.help("multiCoil", key)) # hide
  println("\n") # hide
end # hide
```

## [`"multiCoilMultiEcho"`](@id reco-multi-coil-multi-echo)

The images of all echoes are solved for together from the data of all coils:

```@example reconstructions
image = reconstruct("multiCoilMultiEcho", acqData; reconSize = (N, N), senseMaps, solver = "CGNR", iterations = 10,
                    penalties = [L2(1e-3)])
nothing # hide
```

Example: [Multi-Coil Multi-Echo and Subspace Reconstruction](@ref subspace-reconstruction). The settings are those of `"multiCoil"`.

## [`"multiCoilMultiEchoSubspace"`](@id reco-subspace)

Every echo image is a weighted sum of a few temporal curves, the columns of `basis`, and the weights are reconstructed as coefficient maps. The echo dimension of the result has one entry per curve, and [`applySubspace`](@ref) computes the echo images from it:

```@example reconstructions
basis = ComplexF64.(reshape(exp.(-20.0 .* [2e-2, 4e-2]), 2, 1))
basis ./= sqrt(sum(abs2, basis))
coefficients = reconstruct("multiCoilMultiEchoSubspace", acqData; reconSize = (N, N), senseMaps, basis, solver = "CGNR",
                           iterations = 10, penalties = [L2(1e-3)])
size(coefficients), size(applySubspace(coefficients, basis))
```

Example: [Multi-Coil Multi-Echo and Subspace Reconstruction](@ref subspace-reconstruction). This setting is added to those of `"multiCoil"`:

```@example reconstructions
MRIReco.help("multiCoilMultiEchoSubspace", :basis)
```

## Limits

- If the correction map of a slice is spatially constant, for example zero while the other slices have a map, the default `method = "nfft"` gives `NaN` for this slice and the other methods throw an error, except `"leastsquare"` for a constant other than zero; a map that is zero in every slice is not used. If all samples have the same time, as for `AcquisitionData` created from a k-space array, `"nfft"` gives `NaN`, `"leastsquare"` and `"hist"` throw an error, and `"svd"` does so in some runs ([#360](https://github.com/MagneticResonanceImaging/MRIReco.jl/issues/360)).
- `"hist"` fails for maps with both a relaxation and an off-resonance part and for many maps with only a relaxation part, and `"svd"` for maps whose off-resonance part is spatially constant, zero included ([#360](https://github.com/MagneticResonanceImaging/MRIReco.jl/issues/360)). `"svd"` also fails for `Float32` data and is wrong without an error if the profiles have different sampling times or are too short ([#363](https://github.com/MagneticResonanceImaging/MRIReco.jl/issues/363)).
- The correction map of 3D data makes the reconstruction fail with a `MethodError` ([#361](https://github.com/MagneticResonanceImaging/MRIReco.jl/issues/361)).
