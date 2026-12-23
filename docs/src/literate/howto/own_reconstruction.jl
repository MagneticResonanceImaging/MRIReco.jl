# # [Add an Iterative Reconstruction Type](@id own-reconstruction)
#
# The iterative reconstruction types of MRIReco.jl state their problem for
# [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl), which builds and solves it. A
# reconstruction type of your own states its problem the same way, and it gets the solvers, the penalties and
# constraints, the parallel execution and the result as a Tomogram from MRIReco.jl and TomographicProblems.jl. This
# guide adds a reconstruction type that reconstructs all repetitions of a slice jointly, so that a penalty can act along
# the repetitions, while the built-in types reconstruct each repetition on its own.
#
# A reconstruction type consists of
#
# - an algorithm type, whose fields are the steps and settings of the reconstruction,
# - the problem statement, a method of `MRIReco.iterativeProblem` for each layout of the data that the type supports:
#   `MRIReco.MultiSlice` for two-dimensional encoding, where each slice is a problem of its own, and `MRIReco.Volume`
#   for three-dimensional encoding,
# - optionally, methods that tell MRIReco.jl how the problem differs from the built-in ones.
#
# MRIReco re-exports the macro `@reconstruction` of
# [AbstractImageReconstruction.jl](https://juliaimagerecon.github.io/AbstractImageReconstruction.jl/dev/), the
# functions of TomographicProblems.jl and Tomograms.jl, and the schedulers of
# [OhMyThreads.jl](https://github.com/JuliaFolds2/OhMyThreads.jl). MRISimulation exports a function `numContrasts` of
# its own, so we only import `simulation` from it:

using MRIReco, CairoMakie
using MRISimulation: simulation
using ImageUtils: shepp_logan

# ## The Algorithm
#
# An iterative reconstruction is a subtype of `AbstractIterativeMRIRecoAlgorithm` with the fields `reconSize`,
# `arrayType`, `scheduler` and `solverParams`, which the shared part of the reconstruction uses, see
# [`AbstractIterativeMRIRecoAlgorithm`](@ref). Further fields hold the other steps, here the encoding and the weighting
# of the built-in types. We give the fields the types of the built-in reconstructions, so that a plan of the
# reconstruction can be saved, and defaults:

@reconstruction struct JointRepetitionReconstruction{
        RS <: Union{Nothing, NTuple{D, Int} where D}, AT <: AbstractArray, SC <: Union{Nothing, Symbol, Scheduler},
        E <: AbstractMRIRecoEncodingParameters, W <: AbstractMRIRecoWeightingParameters,
        S <: LeastSquaresSolverParameter} <: AbstractIterativeMRIRecoAlgorithm
    reconSize::RS = nothing
    arrayType::Type{AT} = Array
    scheduler::SC = nothing
    encodingParams::E = EncodingParameters()
    weightingParams::W = DensityWeightingParameters()
    solverParams::S = LeastSquaresSolverParameter()
end

# ## The Problem
#
# The method for two-dimensional encoding returns the domain of the image and the subproblems. The domain is that of
# the built-in types, with the dimensions x, y, z, echo, coil and repetition. `@separable` of TomographicProblems states
# the subproblems: each `@separate` line separates the problem along a dimension, and the statements after it run once
# per subproblem of that dimension. The dimensions that are not separated, here x, y and repetition, form the unknown of
# a subproblem. The last expression is the data term of a subproblem: the encoding operator `A`, its normal operator
# `AHA` and the data `b`. `@storage` is the vector type of the reconstruction, here `Vector{ComplexF64}`, in which the
# data and the operators are built.
#
# The unknown holds the images of all repetitions, one after the other. The encoding operator is therefore a
# block-diagonal operator with one block per repetition, the encoding of the echo, weighted with the square roots of
# the density compensation factors of all repetitions, and the data are the weighted samples of all repetitions. The
# encoding parameters return the encoding operators of all echoes of a slice:

function MRIReco.iterativeProblem(algo::JointRepetitionReconstruction, acqData::AcquisitionData, ::MRIReco.MultiSlice,
                                  reconSize::NTuple)
    numRep = numRepetitions(acqData)
    weights = algo.weightingParams(acqData, reconSize)
    subproblems = @separable begin
        @separate z in 1:numSlices(acqData)
        S = @storage
        F = algo.encodingParams(algo, acqData, reconSize, z, S)
        @separate echo in 1:numContrasts(acqData)
        w = convert(S, weights[echo])
        W = WeightingOp(eltype(S); weights = repeat(w, numRep))
        E = ProdOp(W, DiagOp(F[echo], numRep; copyOpsFn = copy))
        @separate coil in 1:numChannels(acqData)
        b = reduce(vcat, [convert(S, kData(acqData, echo, coil, z; rep)) .* w for rep in 1:numRep])
        DataTerm(A = E, AHA = normalOperator(E; MRIReco.normalOpParams(S)...), b = b)
    end
    return MRIReco.iterativeDomain(acqData, reconSize; coils = numChannels(acqData)), subproblems
end

# The blocks of a `DiagOp` are applied in parallel tasks. An encoding operator keeps buffers, so
# `DiagOp(F[echo], numRep; copyOpsFn = copy)` gives each block a copy of its own. `MRIReco.normalOpParams(S)` builds the
# normal operator in the same way for the storage type. The echoes and coils of a slice share the operators built
# above their `@separate` line, which is safe because they run one after another: only the dimensions of
# `MRIReco.paralleldims` (see below) run in parallel.
#
# The problem statement follows a few rules, which TomographicProblems checks when it builds the subproblems:
#
# - The unknown of a subproblem consists of the dimensions of the domain that are not separated, in the order of the
#   domain, here x, y and repetition. The columns of the operator follow this order, with the first dimension
#   fastest, and `size(A, 2)` is the product of their sizes, here `N * N * numRep`.
# - Each `@separate` runs over as many subproblems as the dimension has entries in the domain. The domain of
#   `MRIReco.iterativeDomain` has `numContrasts(acqData)` echoes, as many coils as its keyword `coils` (1 by default),
#   and the slices and repetitions of the data.
# - The data `b` hold one value per row of the operator, in the same order.
#
# Two methods describe how this problem differs from the built-in ones. The built-in types run the subproblems of
# different repetitions and slices in parallel, see [Parallel Execution](@ref parallel-execution). This type does not
# separate along the repetitions, so only the slices run in parallel. And a sparsifying transform given by name, such
# as `"Wavelet"`, acts on one image, which this type has per repetition:

MRIReco.paralleldims(::JointRepetitionReconstruction, ::MRIReco.MultiSlice) = (:z,)
MRIReco.numimages(::JointRepetitionReconstruction, acqData::AcquisitionData) = numRepetitions(acqData)
nothing #hide

# ## Running the Reconstruction
#
# The data are eight repetitions of a phantom, of which the brightest regions change their intensity from repetition
# to repetition, each simulated with 16 radial profiles:

N = 64
phantom = shepp_logan(N)
frames = [phantom .* (1 .+ 0.5 * sin(2pi * r / 8) .* (phantom .> 0.9)) for r in 1:8]
simParams = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Radial", :numProfiles => 16,
                              :numSamplingPerProfile => 2N)
simulated = [simulation(frame, simParams) for frame in frames]
acqData = AcquisitionData(simulated[1].traj, [s.kdata[1] for _ in 1:1, _ in 1:1, s in simulated];
                          encodingSize = (N, N))
numRepetitions(acqData)

# The penalty `TV` acts along the dimensions it names. Because the repetitions are part of the unknown, it can act
# along `:repetition` as well as along `:x` and `:y`:

regParams = RegularizationParameters(penalties = [TV(0.01; dims = (:x, :y, :repetition))])
solverParams = LeastSquaresSolverParameter(solver = ADMM, iterations = 30, regParams = regParams,
                                           normalizeReg = MeasurementBasedNormalization())
algo = JointRepetitionReconstruction(; reconSize = (N, N), solverParams)
image = reconstruct(algo, acqData)
size(image)

# The result is a Tomogram on the domain of the problem, like the result of the built-in types:

fig = Figure(size = (1000, 260))
for (i, r) in enumerate((1, 3, 5, 7))
    ax = Axis(fig[1, i], title = "Repetition $r", aspect = DataAspect(), yreversed = true)
    heatmap!(ax, abs.(image[:, :, 1, 1, 1, r])', colormap = :grays, colorrange = (0, 1.5))
    hidedecorations!(ax)
end
fig

# ## Next Steps
#
# - A plan of the reconstruction type can be saved and used by name like the built-in types, see
#   [Configure a Reconstruction with Plans](@ref configure-plans) for types that a script defines.
# - A method for `MRIReco.Volume` adds three-dimensional encoding: it states the problem without the `@separate z`
#   line, with the volume as slice 1 of the data. `MRIReco.paralleldims` of the type for `MRIReco.Volume` is then
#   `()`, since the default `(:repetition,)` names a dimension this type does not separate along; with `()`, the
#   subproblems run one after another. The image size `reconSize` then has three entries.
# - MRIReco.jl passes the solved image to `MRIReco.postprocess(algo, acqData, image)` before it returns it. By default
#   this returns the image; a method for the type post-processes it.
# - A reconstruction with other processing steps adds fields for them, for example a motion correction that
#   `MRIReco.iterativeProblem` applies to the data. One that does not solve a single problem has a method of
#   `AbstractImageReconstruction.perform` instead.
# - The documentation of TomographicProblems describes `@separable`, the domains and the data terms in detail.
