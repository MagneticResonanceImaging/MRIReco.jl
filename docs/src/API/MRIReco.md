# MRIReco

MRIReco provides the image reconstruction of the framework. Of the packages in this repository, it depends on MRIBase and MRIOperators. It re-exports both, together with [RegularizedLeastSquares.jl](https://juliaimagerecon.github.io/RegularizedLeastSquares.jl/stable/) and [AbstractImageReconstruction.jl](https://juliaimagerecon.github.io/AbstractImageReconstruction.jl/dev/), so the data types, encoding operators, solvers, regularization terms and the functions for reconstruction plans are available after `using MRIReco`. MRIFiles, MRISampling, MRICoilSensitivities and MRISimulation are independent of MRIReco and have to be loaded separately.

## Browser interface

In an interactive Julia session, start the local server and keep the returned handle.

```julia
using MRIReco
server = MRIRecoUI(port=8080)
```

The browser opens automatically. If the requested port is busy, the server
selects a free loopback port. Use `MRIReco.ui_status(server)` to check the
address. Keep pairing links private. When finished, run `close(server)`.

```@docs
MRIReco.MRIRecoUI
MRIReco.ui
MRIReco.ui_status
MRIReco.pairing_url
```

## Reconstruction

[Reconstruction Parameters](@ref reconstruction-parameters) lists the keys of the parameter dictionary.

```@docs
MRIReco.reconstruction
MRIReco.defaultRecoParams
```

## Reconstruction Plans

`reconstruction` translates the parameter dictionary into a reconstruction plan of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl) and runs it.
A plan for each reconstruction type is stored in `reco_plans/` and can be loaded with `MRIRecoPlan`, e.g.
`MRIRecoPlan("multiCoil")`, or run directly with `reconstruct("multiCoil", acqData; kwargs...)`.
[Configure a Reconstruction with Plans](@ref configure-plans) shows how to use them.

```@autodocs
Modules = [MRIReco]
Pages = ["Algorithms/Algorithms.jl", "Algorithms/Storage.jl", "Algorithms/MRIRecoContext.jl", "Algorithms/Direct.jl"]
Private = false
```

### Iterative Reconstructions

```@autodocs
Modules = [MRIReco]
Pages = ["Iterative/Iterative.jl", "Iterative/IterativeContextParameters.jl", "Iterative/Standard.jl",
         "Iterative/MultiEcho.jl", "Iterative/MultiCoil.jl", "Iterative/MultiCoilMultiEcho.jl",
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

## Deprecated Reconstruction Functions

Before reconstruction plans, `reconstruction` called one of the following functions. They are deprecated.

```@docs
MRIReco.reconstruction_simple
MRIReco.reconstruction_multiEcho
MRIReco.reconstruction_multiCoil
MRIReco.reconstruction_multiCoilMultiEcho
```

## Tools

```@autodocs
Modules = [MRIReco]
Pages = ["Tools/PreProcess.jl", "Tools/Regridding.jl", "Tools/Subspace.jl", "Tools/ErrorMeasures.jl",
         "Tools/NoiseDeCorr.jl"]
Private = false
```
