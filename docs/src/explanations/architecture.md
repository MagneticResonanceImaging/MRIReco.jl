# Package Architecture

MRIReco.jl is a family of packages that are developed together in one repository. This page explains how the functionality is divided between the packages, how they depend on each other and which general-purpose packages they build on. The design of the framework is described in more detail in the [MRIReco.jl paper](https://doi.org/10.1002/mrm.28792).

## Building on the Julia Ecosystem

Julia's package manager installs the dependencies of a package automatically, which makes it cheap to divide functionality between packages. MRIReco.jl uses this to implement only the parts that are specific to MRI and relies on general-purpose packages for the rest. The most important ones are

- [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl), which states a reconstruction as an inverse problem with its regularization terms, such as ℓ1, ℓ2 and total variation, and solves it,
- [RegularizedLeastSquares.jl](https://juliaimagerecon.github.io/RegularizedLeastSquares.jl/stable/), which provides the iterative solvers that TomographicProblems.jl uses, such as CGNR, FISTA and ADMM,
- [AbstractImageReconstruction.jl](https://juliaimagerecon.github.io/AbstractImageReconstruction.jl/dev/), which provides the interface for reconstruction algorithms, their parameters and the reconstruction plans from which MRIReco.jl builds its reconstructions, see [Configure a Reconstruction with Plans](@ref configure-plans),
- [LinearOperatorCollection.jl](https://juliaimagerecon.github.io/LinearOperatorCollection.jl/stable/), which provides general linear operators, for example Fourier and wavelet operators,
- [NFFT.jl](https://juliamath.github.io/NFFT.jl/stable/), which computes the non-uniform fast Fourier transform needed for non-Cartesian trajectories, and
- [Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl), which stores reconstructed images together with their dimensions and their grid in physical space.

None of these packages is specific to MRI. Putting such general functionality into separate packages is one of the design goals of MRIReco.jl, because other projects can then use it as well. RegularizedLeastSquares.jl and LinearOperatorCollection.jl, for example, are also used by [MPIReco.jl](https://magneticparticleimaging.github.io/MPIReco.jl/stable/) for magnetic particle imaging, so improvements made for one imaging modality benefit the other.

## Packages in This Repository

The repository contains seven packages, which are registered separately. In the following diagram, each package builds on the packages below it:

![Package architecture: MRIBase at the bottom; MRIOperators, MRIFiles, MRISampling and MRICoilSensitivities on top of it; MRIReco and MRISimulation on top of MRIOperators. MRIReco, MRIOperators and MRIBase are loaded with using MRIReco; the other packages are loaded separately.](../assets/package-architecture.svg)

[MRIBase](../API/MRIBase.md) is the foundation. It defines the data types that the other packages exchange, such as [`RawAcquisitionData`](@ref), [`AcquisitionData`](@ref) and [`Trajectory`](@ref), and does not depend on any other package of the repository. These data types are explained on the [Data Model](@ref data-model) page. All other packages build on MRIBase:

- [MRIOperators](../API/MRIOperators.md) implements the [encoding operators](@ref signal-model), which map an image to k-space data. Besides Fourier operators for Cartesian and non-Cartesian trajectories, it provides operators for coil sensitivities, off-resonance, relaxation and subspace models, which are combined into the encoding operator of an acquisition. It builds on LinearOperatorCollection.jl and NFFT.jl.
- [MRIFiles](../API/MRIFiles.md) reads and writes ISMRMRD files and reads data from Bruker scanners.
- [MRISampling](../API/MRISampling.md) generates undersampling patterns and applies them to acquisition data.
- [MRICoilSensitivities](../API/MRICoilSensitivities.md) estimates coil sensitivities, for example with ESPIRiT, and compresses the data of many coils into fewer virtual coils.
- [MRISimulation](../API/MRISimulation.md) simulates k-space data of an image, taking into account coil sensitivities, off-resonance and relaxation. It uses the Fourier encoding operators of MRIOperators.
- [MRIReco](../API/MRIReco.md) provides the [`reconstruction`](@ref) function, which states the reconstruction with the encoding operators of MRIOperators as a problem of TomographicProblems.jl, with its regularization terms, and solves it with the solvers of RegularizedLeastSquares.jl.

## What `using MRIReco` Loads

MRIReco re-exports MRIBase, MRIOperators, TomographicProblems.jl, Tomograms.jl, RegularizedLeastSquares.jl, AbstractImageReconstruction.jl and [OhMyThreads.jl](https://github.com/JuliaFolds2/OhMyThreads.jl), whose schedulers select how the parts of a reconstruction run in parallel, see [Parallel Execution](@ref parallel-execution). MRIOperators in turn re-exports LinearOperatorCollection.jl. After `using MRIReco`, the data types, the encoding operators, the general linear operators, the regularization terms, the solvers, the image type `Tomogram`, the schedulers and the functions for reconstruction plans are therefore all available. The other four packages are independent of MRIReco and have to be loaded explicitly, for example

```julia
using MRIReco, MRIFiles, MRICoilSensitivities
```

These packages use MRIBase internally but do not re-export it. When one of them is used without MRIReco, MRIBase has to be loaded as well to access its data types:

```julia
using MRIBase, MRIFiles
```

## Using the Packages on Their Own

The division into packages allows using parts of the framework without the reconstruction. Converting raw data between file formats, for example, only needs MRIBase and MRIFiles, and undersampling patterns can be designed with MRISampling. The MRI simulator [KomaMRI.jl](https://juliahealth.org/KomaMRI.jl/stable/) uses the data types of MRIBase for the raw data it simulates and MRIFiles to store them in ISMRMRD files.

## GPU Support

GPU support is implemented in package extensions of MRIOperators and MRIReco, which build on the vendor-independent packages [GPUArrays.jl](https://github.com/JuliaGPU/GPUArrays.jl) and [KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl). The extensions are loaded automatically together with a GPU backend such as CUDA.jl or AMDGPU.jl and do not add to the loading time otherwise. [GPU Acceleration](@ref gpu-acceleration) explains the approach in more detail, and [Run a Reconstruction on the GPU](@ref gpu-reconstruction) shows how to use it.
