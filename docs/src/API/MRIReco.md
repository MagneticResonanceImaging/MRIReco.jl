# MRIReco

MRIReco provides the image reconstruction of the framework. Of the packages in this repository, it depends on MRIBase and MRIOperators. It re-exports both, together with [RegularizedLeastSquares.jl](https://juliaimagerecon.github.io/RegularizedLeastSquares.jl/stable/) and [AbstractImageReconstruction.jl](https://juliaimagerecon.github.io/AbstractImageReconstruction.jl/dev/), so the data types, encoding operators, solvers, regularization terms and the functions for reconstruction plans are available after `using MRIReco`. MRIFiles, MRISampling, MRICoilSensitivities and MRISimulation are independent of MRIReco and have to be loaded separately.

## Reconstruction

[Reconstructions](@ref reconstructions) describes the reconstructions with all settings of their forms. Behind each form is a reconstruction plan of [AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl). Both are stored in the folder `reconstructions`. [Configure a Reconstruction](@ref configure-plans) shows how to use them.

```@autodocs
Modules = [MRIReco]
Pages = ["Algorithms/Algorithms.jl", "Algorithms/Plans.jl", "Algorithms/Direct.jl", "deprecated.jl"]
Private = false
```

```@docs
MRIReco.MRIReco
MRIReco.help
```

### Iterative Reconstructions

```@autodocs
Modules = [MRIReco]
Pages = ["Iterative/Iterative.jl", "Iterative/Standard.jl", "Iterative/MultiEcho.jl", "Iterative/MultiCoil.jl", "Iterative/MultiCoilMultiEcho.jl",
         "Iterative/MultiCoilMultiEchoSubspace.jl"]
Private = false
```

### Parameters

```@autodocs
Modules = [MRIReco]
Pages = ["Parameters/EncodingParameters.jl", "Parameters/WeightingParameters.jl", "Parameters/CoilParameters.jl",
         "Parameters/SolverParameters.jl"]
Private = false
```

## Tools

```@autodocs
Modules = [MRIReco]
Pages = ["Tools/PreProcess.jl", "Tools/Regridding.jl", "Tools/Subspace.jl", "Tools/ErrorMeasures.jl",
         "Tools/NoiseDeCorr.jl", "Tools/ImageData.jl"]
Private = false
```
