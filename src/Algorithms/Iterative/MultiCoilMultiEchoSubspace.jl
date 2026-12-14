export MultiCoilMultiEchoSubspaceReconstruction

"""
    MultiCoilMultiEchoSubspaceReconstruction{P} <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"multiCoilMultiEchoSubspace"`: a SENSE-type iterative image reconstruction which
reconstructs all contrasts jointly using a subspace basis. Its result holds one coefficient map per basis
function. Different slices are reconstructed independently.

Its parameter is a [`MultiCoilIterativeParameters`](@ref), whose field `encodingParams` has to be a
[`SubspaceEncodingParameters`](@ref) with the basis.
"""
@reconstruction mutable struct MultiCoilMultiEchoSubspaceReconstruction{P <: MultiCoilIterativeParameters} <: AbstractIterativeMRIRecoAlgorithm
  @parameter parameter::P
  numBasis::Union{Nothing, Int64} = nothing

  @init function getBasisNumber(algo::MultiCoilMultiEchoSubspaceReconstruction)
    encoding = algo.parameter.encodingParams
    if encoding isa SubspaceEncodingParameters
      algo.numBasis = size(encoding.basis, 2)
    else
      throw(ArgumentError("Subspace reconstruction requires SubspaceEncodingParameters, found $(typeof(encoding))"))
    end
  end
end

numimages(algo::MultiCoilMultiEchoSubspaceReconstruction, ::AcquisitionData) = algo.numBasis

# the encoding of all contrasts, which the SubspaceEncodingParameters project on the basis
(ep::EncodingParameters)(::MultiCoilMultiEchoSubspaceReconstruction, acqData::AcquisitionData, reconSize::NTuple,
                         slice::Int, S, senseMaps) =
  encodingOp_multiEcho_parallel(acqData, reconSize, senseMaps; slice, buildEncodingParams(ep, S)...)

# the operators of your own for all contrasts of a slice, which the SubspaceEncodingParameters project on the basis
(ep::CustomEncodingParameters)(::MultiCoilMultiEchoSubspaceReconstruction, acqData, reconSize, slice::Int, S,
                               args...) = ep.encodingOps[slice]

# the echo dimension of the image holds the coefficients of the basis functions, not the contrasts
(params::MultiCoilIterativeParameters)(algo::MultiCoilMultiEchoSubspaceReconstruction, acqData::AcquisitionData,
                                       layout::AcquisitionLayout, reconSize::NTuple) =
  multiCoilMultiEchoProblem(params, algo, acqData, layout, reconSize, algo.numBasis; echotimes = false)
