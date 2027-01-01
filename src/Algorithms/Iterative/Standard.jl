export StandardReconstruction

"""
    StandardReconstruction <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"standard"`: an iterative image reconstruction which reconstructs the data of all coils,
contrasts, slices and repetitions independently. The values outside the field of view of circular trajectories are set
to zero.

# Fields
- `reconSize` - Size of the image (default: `nothing`, the encoding size)
- `arrayType` - Array type of the reconstruction (default: `Array`)
- `scheduler` - Scheduler of the subproblems that run in parallel, see [`AbstractIterativeMRIRecoAlgorithm`](@ref)
  (default: `nothing`)
- `encodingParams` - Encoding operator parameters
- `weightingParams` - Sampling weighting parameters
- `solverParams` - Least squares solver parameters
"""
@reconstruction struct StandardReconstruction{
    RS <: Union{Nothing, NTuple{D, Int64} where D},
    AT <: AbstractArray,
    SC <: Union{Nothing, Symbol, OhMyThreads.Scheduler},
    E <: AbstractMRIRecoEncodingParameters,
    W <: AbstractMRIRecoWeightingParameters,
    S <: LeastSquaresSolverParameter
} <: AbstractIterativeMRIRecoAlgorithm
  "The size of the image. The encoding size of the data if not given."
  reconSize::RS = nothing
  "The array type of the device, such as `CuArray` for an NVIDIA GPU."
  arrayType::Type{AT} = Array
  "How slices and repetitions run in parallel, such as `:serial` for one after another. It changes the computing time, not the image."
  scheduler::SC = nothing
  encodingParams::E
  weightingParams::W
  solverParams::S
end

function iterativeProblem(algo::StandardReconstruction, acqData::AcquisitionData, ::MultiSlice,
                          reconSize::NTuple)
  numContr, numChan = numContrasts(acqData), numChannels(acqData)
  weights = algo.weightingParams(acqData, reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    S = @storage
    F = algo.encodingParams(algo, acqData, reconSize, z, S)
    @separate echo in 1:numContr
    w = tostorage(S, weights[echo])
    W = WeightingOp(eltype(S); weights = w)
    @separate coil in 1:numChan
    E = ProdOp(W, F[echo])
    b = tostorage(S, kData(acqData, echo, coil, z; rep = repetition)) .* w
    DataTerm(A = E, AHA = normalOperator(E; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; coils = numChan), subproblems
end

function iterativeProblem(algo::StandardReconstruction, acqData::AcquisitionData, ::Volume,
                          reconSize::NTuple)
  numContr, numChan = numContrasts(acqData), numChannels(acqData)
  weights = algo.weightingParams(acqData, reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    S = @storage
    F = algo.encodingParams(algo, acqData, reconSize, 1, S)
    @separate echo in 1:numContr
    w = tostorage(S, weights[echo])
    W = WeightingOp(eltype(S); weights = w)
    @separate coil in 1:numChan
    E = ProdOp(W, F[echo])
    b = tostorage(S, kData(acqData, echo, coil, 1; rep = repetition)) .* w
    DataTerm(A = E, AHA = normalOperator(E; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; coils = numChan), subproblems
end

postprocess(::StandardReconstruction, acqData::AcquisitionData, image::Tomograms.AbstractTomogram) =
  shutter!(image, acqData)
