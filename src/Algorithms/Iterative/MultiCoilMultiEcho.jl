export MultiCoilMultiEchoReconstruction

"""
    MultiCoilMultiEchoReconstruction{P} <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"multiCoilMultiEcho"`: a SENSE-type iterative image reconstruction which reconstructs all
contrasts jointly. Different slices are reconstructed independently. Its parameter is a
[`MultiCoilIterativeParameters`](@ref).
"""
@reconstruction mutable struct MultiCoilMultiEchoReconstruction{P <: MultiCoilIterativeParameters} <: AbstractIterativeMRIRecoAlgorithm
  @parameter parameter::P
end

numimages(::MultiCoilMultiEchoReconstruction, acqData::AcquisitionData) = numContrasts(acqData)

(ep::EncodingParameters)(::MultiCoilMultiEchoReconstruction, acqData::AcquisitionData, reconSize::NTuple,
                         slice::Int, S, senseMaps) =
  encodingOp_multiEcho_parallel(acqData, reconSize, senseMaps; slice, buildEncodingParams(ep, S)...)

# one operator for all contrasts per slice
(ep::CustomEncodingParameters)(::MultiCoilMultiEchoReconstruction, acqData, reconSize, slice::Int, S, args...) =
  ep.encodingOps[slice]

# the problem of the reconstructions that solve for all contrasts, or their basis coefficients, of a slice or volume
# at once; `echoes` is the length of the echo dimension of the image, which holds the echo times if `echotimes`
function multiCoilMultiEchoProblem(params::MultiCoilIterativeParameters, algo, acqData::AcquisitionData,
                                   layout::MultiSlice, reconSize::NTuple, echoes::Int; echotimes::Bool = true)
  numChan, numContr = numChannels(acqData), numContrasts(acqData)
  L_inv, senseMaps = params.coilParams(acqData, params.arrayType; layout.red3d)
  # the data hold the samples of all coils of an echo, echo after echo
  weights = reduce(vcat, [repeat(w, numChan) for w in params.weightingParams(acqData, reconSize)])
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    S = @storage
    w = tostorage(S, weights)
    A = ProdOp(WeightingOp(eltype(S); weights = w), params.encodingParams(algo, acqData, reconSize, z, S, senseMaps))
    b = tostorage(S, multiCoilMultiEchoData(acqData, z; rep = repetition)) .* w
    b = decorrelate(b, L_inv, numChan, [length(acqData.kdata[j, z, repetition]) for j in 1:numContr])
    DataTerm(A = A, AHA = normalOperator(A; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; echoes, echotimes), subproblems
end

function multiCoilMultiEchoProblem(params::MultiCoilIterativeParameters, algo, acqData::AcquisitionData,
                                   ::Volume, reconSize::NTuple, echoes::Int; echotimes::Bool = true)
  numChan, numContr = numChannels(acqData), numContrasts(acqData)
  L_inv, senseMaps = params.coilParams(acqData, params.arrayType)
  weights = reduce(vcat, [repeat(w, numChan) for w in params.weightingParams(acqData, reconSize)])
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    S = @storage
    w = tostorage(S, weights)
    A = ProdOp(WeightingOp(eltype(S); weights = w), params.encodingParams(algo, acqData, reconSize, 1, S, senseMaps))
    b = tostorage(S, multiCoilMultiEchoData(acqData, 1; rep = repetition)) .* w
    b = decorrelate(b, L_inv, numChan, [length(acqData.kdata[j, 1, repetition]) for j in 1:numContr])
    DataTerm(A = A, AHA = normalOperator(A; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; echoes, echotimes), subproblems
end

(params::MultiCoilIterativeParameters)(algo::MultiCoilMultiEchoReconstruction, acqData::AcquisitionData,
                                       layout::AcquisitionLayout, reconSize::NTuple) =
  multiCoilMultiEchoProblem(params, algo, acqData, layout, reconSize, numContrasts(acqData))
