export MultiCoilMultiEchoReconstruction

"""
    MultiCoilMultiEchoReconstruction <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"multiCoilMultiEcho"`: a SENSE-type iterative image reconstruction which reconstructs all
contrasts jointly. Different slices are reconstructed independently. It has the fields of
[`MultiCoilReconstruction`](@ref).
"""
@reconstruction struct MultiCoilMultiEchoReconstruction{
    RS <: Union{Nothing, NTuple{D, Int64} where D},
    AT <: AbstractArray,
    SC <: Union{Nothing, Symbol, OhMyThreads.Scheduler},
    E <: AbstractMRIRecoEncodingParameters,
    W <: AbstractMRIRecoWeightingParameters,
    S <: LeastSquaresSolverParameter,
    C <: AbstractCoilParameters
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
  coilParams::C
end

numimages(::MultiCoilMultiEchoReconstruction, acqData::AcquisitionData) = numContrasts(acqData)

(ep::EncodingParameters)(::Type{<:MultiCoilMultiEchoReconstruction}, acqData::AcquisitionData, reconSize::NTuple,
                         slice::Int, S, senseMaps) =
  encodingOp_multiEcho_parallel(acqData, reconSize, senseMaps; slice, buildEncodingParams(ep, S)...)

# one operator for all contrasts per slice
(ep::CustomEncodingParameters)(::Type{<:MultiCoilMultiEchoReconstruction}, acqData, reconSize, slice::Int, S, args...) =
  ep.encodingOps[slice]

# the problem of the reconstructions that solve for all contrasts, or their basis coefficients, of a slice or volume
# at once; `echoes` is the length of the echo dimension of the image, which holds the echo times if `echotimes`
function multiCoilMultiEchoProblem(algo, acqData::AcquisitionData, layout::MultiSlice, reconSize::NTuple,
                                   echoes::Int; echotimes::Bool = true)
  numChan, numContr = numChannels(acqData), numContrasts(acqData)
  L_inv, senseMaps = algo.coilParams(acqData, algo.arrayType; layout.red3d)
  # the data hold the samples of all coils of an echo, echo after echo
  weights = reduce(vcat, [repeat(w, numChan) for w in algo.weightingParams(acqData, reconSize)])
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    S = @storage
    w = tostorage(S, weights)
    A = ProdOp(WeightingOp(eltype(S); weights = w), algo.encodingParams(algo, acqData, reconSize, z, S, senseMaps))
    b = tostorage(S, multiCoilMultiEchoData(acqData, z; rep = repetition)) .* w
    b = decorrelate(b, L_inv, numChan, [length(acqData.kdata[j, z, repetition]) for j in 1:numContr])
    DataTerm(A = A, AHA = normalOperator(A; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; echoes, echotimes), subproblems
end

function multiCoilMultiEchoProblem(algo, acqData::AcquisitionData, ::Volume, reconSize::NTuple,
                                   echoes::Int; echotimes::Bool = true)
  numChan, numContr = numChannels(acqData), numContrasts(acqData)
  L_inv, senseMaps = algo.coilParams(acqData, algo.arrayType)
  weights = reduce(vcat, [repeat(w, numChan) for w in algo.weightingParams(acqData, reconSize)])
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    S = @storage
    w = tostorage(S, weights)
    A = ProdOp(WeightingOp(eltype(S); weights = w), algo.encodingParams(algo, acqData, reconSize, 1, S, senseMaps))
    b = tostorage(S, multiCoilMultiEchoData(acqData, 1; rep = repetition)) .* w
    b = decorrelate(b, L_inv, numChan, [length(acqData.kdata[j, 1, repetition]) for j in 1:numContr])
    DataTerm(A = A, AHA = normalOperator(A; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; echoes, echotimes), subproblems
end

iterativeProblem(algo::MultiCoilMultiEchoReconstruction, acqData::AcquisitionData, layout::AcquisitionLayout,
                 reconSize::NTuple) =
  multiCoilMultiEchoProblem(algo, acqData, layout, reconSize, numContrasts(acqData))
