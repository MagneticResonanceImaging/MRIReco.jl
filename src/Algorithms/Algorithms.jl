export AbstractMRIRecoAlgorithm
abstract type AbstractMRIRecoAlgorithm <: AbstractImageReconstructionAlgorithm end

export AbstractDirectMRIRecoAlgorithm
abstract type AbstractDirectMRIRecoAlgorithm <: AbstractMRIRecoAlgorithm end

export AbstractIterativeMRIRecoAlgorithm
"""
    AbstractIterativeMRIRecoAlgorithm <: AbstractMRIRecoAlgorithm

Abstract type of the iterative reconstruction algorithms. An algorithm states its inverse problem for
[TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl), which solves it: the domain of the
image and the data term of each subproblem. See "Connect a Modality Package" of TomographicProblems for domains,
subproblems and data terms.

# Required Fields
- `reconSize` - Size of the image, or `nothing` for the encoding size of the data
- `arrayType` - Array type of the reconstruction, such as `Array` or a GPU array type
- `scheduler` - OhMyThreads scheduler, or its name, with which the subproblems of different repetitions and, for
  two-dimensional data, slices run in parallel tasks; `:serial` runs them one after another, and `nothing` takes a
  dynamic scheduler on the CPU and a serial one on the GPU
- `solverParams` - The [`LeastSquaresSolverParameter`](@ref) of the reconstruction

An algorithm adds the fields of its own processing steps.

# Interface

    MRIReco.iterativeProblem(algo, acqData, layout::MRIReco.MultiSlice, reconSize) -> (xdomain, subproblems)
    MRIReco.iterativeProblem(algo, acqData, layout::MRIReco.Volume, reconSize) -> (xdomain, subproblems)

The problem of the algorithm for the layout of the data: `MultiSlice` for two-dimensional encoding, where each
slice of size `reconSize` is a problem of its own, and `Volume` for three-dimensional encoding, where the volume of
size `reconSize` is one problem. The methods return the domain of the image, usually `MRIReco.iterativeDomain`, and
the subproblems, usually stated with `@separable` of TomographicProblems: the dimensions the problem separates along,
with the data term (operator, normal operator, data) of each subproblem. Build the operators per repetition and, for
`MultiSlice`, per slice, the subproblems that run in parallel, for the storage type `@storage`. `layout.red3d` of
`MultiSlice` is `true` if three-dimensional data is reconstructed slice by slice, see [`CoilParameters`](@ref). An
algorithm implements the layouts it supports.

    MRIReco.paralleldims(algo, layout) -> Tuple

The dimensions whose subproblems run in parallel, by default `(:repetition, :z)` for `MultiSlice` and
`(:repetition,)` for `Volume`. An algorithm that does not separate along one of them, for example one that
reconstructs all repetitions jointly, adds a method with the dimensions it separates along; with `()`, all
subproblems run one after another.

    MRIReco.postprocess(algo, acqData, image::Tomogram) -> result

Post-processing of the solved image, which is on `xdomain`; by default the image itself.

The reconstruction itself is the same for all iterative algorithms: it determines the layout and the image size, builds
the problem with the penalties of `solverParams`, solves it and post-processes the image. An algorithm that runs
differently adds a method of `AbstractImageReconstruction.perform`.
"""
abstract type AbstractIterativeMRIRecoAlgorithm <: AbstractMRIRecoAlgorithm end

export AbstractMRIRecoParameters
abstract type AbstractMRIRecoParameters <: AbstractImageReconstructionParameters end

export AbstractMRIModality, MRI
"""
    AbstractMRIModality <: AbstractModality

Supertype of the modalities of MRI (AbstractImageReconstruction.jl). MRIReco saves and loads the values of plan files
for all of them. A package with plans and algorithms of its own defines its own modality,
`struct MyMRI <: AbstractMRIModality end`, with its own registry.
"""
abstract type AbstractMRIModality <: AbstractModality end

"""
    MRI() <: AbstractMRIModality

The modality of MRIReco (AbstractImageReconstruction.jl): its registry holds the plans of the reconstruction types,
found by name in [`reconstruct`](@ref) and [`MRIRecoPlan`](@ref), and the modules whose types plan files name.
`addplans!(MRI(), folder)` adds a folder of plans of your own, which is searched first, `addmodule!(MRI(), module)` a
module with parameters of your own, and [`MRIRecoPlans`](@ref) lists the plans.
"""
struct MRI <: AbstractMRIModality end
AbstractImageReconstruction.modality(::Type{<:AbstractMRIRecoAlgorithm}) = MRI()

include("Plans.jl")
include("Direct.jl")

include("Parameters/Parameters.jl")
include("Iterative/Iterative.jl")
