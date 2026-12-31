export MultiEchoReconstruction

"""
    MultiEchoReconstruction <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"multiEcho"`: an iterative image reconstruction which reconstructs all contrasts jointly. The
data of each coil, slice and repetition is a subproblem of its own, with the images of all echoes as unknown.

# Fields
- `reconSize` - Size of the image (default: `nothing`, the encoding size)
- `arrayType` - Array type of the reconstruction (default: `Array`)
- `scheduler` - Scheduler of the subproblems that run in parallel, see [`AbstractIterativeMRIRecoAlgorithm`](@ref)
  (default: `nothing`)
- `encodingParams` - Encoding operator parameters
- `weightingParams` - Sampling weighting parameters
- `solverParams` - Least squares solver parameters
"""
@reconstruction struct MultiEchoReconstruction{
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

numimages(::MultiEchoReconstruction, acqData::AcquisitionData) = numContrasts(acqData)

(ep::EncodingParameters)(::Type{<:MultiEchoReconstruction}, acqData::AcquisitionData, reconSize::NTuple,
                         slice::Int, S) =
  encodingOp_multiEcho(acqData, reconSize; slice, buildEncodingParams(ep, S)...)

# one operator for all contrasts per slice
(ep::CustomEncodingParameters)(::Type{<:MultiEchoReconstruction}, acqData, reconSize, slice::Int, S, args...) =
  ep.encodingOps[slice]

function iterativeProblem(algo::MultiEchoReconstruction, acqData::AcquisitionData, ::MultiSlice,
                          reconSize::NTuple)
  numChan = numChannels(acqData)
  # the data of a coil hold the samples of all echoes, echo after echo
  weights = reduce(vcat, algo.weightingParams(acqData, reconSize))
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    S = @storage
    w = tostorage(S, weights)
    E = ProdOp(WeightingOp(eltype(S); weights = w), algo.encodingParams(algo, acqData, reconSize, z, S))
    @separate coil in 1:numChan
    b = tostorage(S, multiEchoData(acqData, coil, z; rep = repetition)) .* w
    DataTerm(A = E, AHA = normalOperator(E; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; coils = numChan), subproblems
end

function iterativeProblem(algo::MultiEchoReconstruction, acqData::AcquisitionData, ::Volume,
                          reconSize::NTuple)
  numChan = numChannels(acqData)
  weights = reduce(vcat, algo.weightingParams(acqData, reconSize))
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    S = @storage
    w = tostorage(S, weights)
    E = ProdOp(WeightingOp(eltype(S); weights = w), algo.encodingParams(algo, acqData, reconSize, 1, S))
    @separate coil in 1:numChan
    b = tostorage(S, multiEchoData(acqData, coil, 1; rep = repetition)) .* w
    DataTerm(A = E, AHA = normalOperator(E; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; coils = numChan), subproblems
end
