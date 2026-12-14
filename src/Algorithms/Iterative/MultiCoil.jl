export MultiCoilReconstruction
export MultiCoilIterativeParameters

"""
    MultiCoilIterativeParameters <: AbstractIterativeRecoParameters

Parameters of the SENSE-type iterative reconstructions [`MultiCoilReconstruction`](@ref),
[`MultiCoilMultiEchoReconstruction`](@ref) and [`MultiCoilMultiEchoSubspaceReconstruction`](@ref).

# Fields
- `reconSize` - Size of the image (default: `nothing`, the encoding size)
- `arrayType` - Array type of the reconstruction (default: `Array`)
- `scheduler` - Scheduler of the subproblems that run in parallel, see [`AbstractIterativeRecoParameters`](@ref)
  (default: `nothing`)
- `encodingParams` - Encoding operator parameters
- `weightingParams` - Sampling weighting parameters
- `solverParams` - Least squares solver parameters
- `coilParams` - Coil sensitivity and noise decorrelation parameters

# Callable Interface
    (params::MultiCoilIterativeParameters)(algo, acqData, layout, reconSize) -> (xdomain, subproblems)
    (params::MultiCoilIterativeParameters)(algo, acqData, image) -> image

The algorithm decides how the data separates; see [`MultiCoilReconstruction`](@ref),
[`MultiCoilMultiEchoReconstruction`](@ref) and [`MultiCoilMultiEchoSubspaceReconstruction`](@ref).
"""
@parameter struct MultiCoilIterativeParameters{
    RS <: Union{Nothing, NTuple{D, Int64} where D},
    AT <: AbstractArray,
    SC <: Union{Nothing, Symbol, OhMyThreads.Scheduler},
    E <: AbstractMRIRecoEncodingParameters,
    W <: AbstractMRIRecoWeightingParameters,
    S <: LeastSquaresSolverParameter,
    C <: AbstractCoilParameters
} <: AbstractIterativeRecoParameters
  reconSize::RS = nothing
  arrayType::Type{AT} = Array
  scheduler::SC = nothing
  encodingParams::E
  weightingParams::W
  solverParams::S
  coilParams::C
end

"""
    MultiCoilReconstruction{P} <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"multiCoil"`: a SENSE-type iterative image reconstruction. Different slices and contrasts
are reconstructed independently. Its parameter is a [`MultiCoilIterativeParameters`](@ref).
"""
@reconstruction mutable struct MultiCoilReconstruction{P <: MultiCoilIterativeParameters} <: AbstractIterativeMRIRecoAlgorithm
  @parameter parameter::P
end

(ep::EncodingParameters)(::MultiCoilReconstruction, acqData::AcquisitionData, reconSize::NTuple, slice::Int, S,
                         senseMaps) =
  encodingOps_parallel(acqData, reconSize, senseMaps; slice, buildEncodingParams(ep, S)...)

function (params::MultiCoilIterativeParameters)(algo::MultiCoilReconstruction, acqData::AcquisitionData,
                                                layout::MultiSlice, reconSize::NTuple)
  numChan = numChannels(acqData)
  L_inv, senseMaps = params.coilParams(acqData, params.arrayType; layout.red3d)
  weights = params.weightingParams(acqData, reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    S = @storage
    E = params.encodingParams(algo, acqData, reconSize, z, S, senseMaps)
    @separate echo in 1:numContrasts(acqData)
    # the data hold the samples of all coils, coil after coil
    w = tostorage(S, weights[echo])
    A = ProdOp(WeightingOp(eltype(S); weights = w, rep = numChan), E[echo])
    b = decorrelate(tostorage(S, multiCoilData(acqData, echo, z; rep = repetition)) .* repeat(w, numChan), L_inv,
                    numChan)
    DataTerm(A = A, AHA = normalOperator(A; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize), subproblems
end

function (params::MultiCoilIterativeParameters)(algo::MultiCoilReconstruction, acqData::AcquisitionData,
                                                ::Volume, reconSize::NTuple)
  numChan = numChannels(acqData)
  L_inv, senseMaps = params.coilParams(acqData, params.arrayType)
  weights = params.weightingParams(acqData, reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    S = @storage
    E = params.encodingParams(algo, acqData, reconSize, 1, S, senseMaps)
    @separate echo in 1:numContrasts(acqData)
    w = tostorage(S, weights[echo])
    A = ProdOp(WeightingOp(eltype(S); weights = w, rep = numChan), E[echo])
    b = decorrelate(tostorage(S, multiCoilData(acqData, echo, 1; rep = repetition)) .* repeat(w, numChan), L_inv,
                    numChan)
    DataTerm(A = A, AHA = normalOperator(A; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize), subproblems
end

(params::MultiCoilIterativeParameters)(algo::MultiCoilReconstruction, acqData::AcquisitionData,
                                       image::Tomograms.AbstractTomogram) = shutter!(image, acqData)
