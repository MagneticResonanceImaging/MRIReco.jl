export MultiCoilMultiEchoSubspaceReconstruction

"""
    MultiCoilMultiEchoSubspaceReconstruction <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"multiCoilMultiEchoSubspace"`: a SENSE-type iterative image reconstruction which
reconstructs all contrasts jointly using a subspace basis. Its result holds one coefficient map per basis
function. Different slices are reconstructed independently.

It has the fields of [`MultiCoilReconstruction`](@ref), and `encodingParams` has to be a
[`SubspaceEncodingParameters`](@ref) with the basis.
"""
@reconstruction struct MultiCoilMultiEchoSubspaceReconstruction{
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
  "Number of basis functions"
  @state numBasis::Int
end

function AbstractImageReconstruction.initstate(::Type{<:MultiCoilMultiEchoSubspaceReconstruction}, fields)
  encoding = fields.encodingParams
  if !(encoding isa SubspaceEncodingParameters)
    throw(ArgumentError("Subspace reconstruction requires SubspaceEncodingParameters, found $(typeof(encoding))"))
  end
  return (; numBasis = size(encoding.basis, 2))
end

numimages(algo::MultiCoilMultiEchoSubspaceReconstruction, ::AcquisitionData) = algo.numBasis

# the encoding of all contrasts, which the SubspaceEncodingParameters project on the basis
(ep::EncodingParameters)(::Type{<:MultiCoilMultiEchoSubspaceReconstruction}, acqData::AcquisitionData,
                         reconSize::NTuple, slice::Int, S, senseMaps) =
  encodingOp_multiEcho_parallel(acqData, reconSize, senseMaps; slice, buildEncodingParams(ep, S)...)

# the operators of your own for all contrasts of a slice, which the SubspaceEncodingParameters project on the basis
(ep::CustomEncodingParameters)(::Type{<:MultiCoilMultiEchoSubspaceReconstruction}, acqData, reconSize, slice::Int, S,
                               args...) = ep.encodingOps[slice]

# the echo dimension of the image holds the coefficients of the basis functions, not the contrasts
iterativeProblem(algo::MultiCoilMultiEchoSubspaceReconstruction, acqData::AcquisitionData, layout::AcquisitionLayout,
                 reconSize::NTuple) =
  multiCoilMultiEchoProblem(algo, acqData, layout, reconSize, algo.numBasis; echotimes = false)
