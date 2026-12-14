export MultiEchoReconstruction
export MultiEchoIterativeParameters

"""
    MultiEchoIterativeParameters <: AbstractIterativeRecoParameters

Parameters of the iterative reconstruction [`MultiEchoReconstruction`](@ref).

# Fields
- `reconSize` - Size of the image (default: `nothing`, the encoding size)
- `arrayType` - Array type of the reconstruction (default: `Array`)
- `scheduler` - Scheduler of the subproblems that run in parallel, see [`AbstractIterativeRecoParameters`](@ref)
  (default: `nothing`)
- `encodingParams` - Encoding operator parameters
- `weightingParams` - Sampling weighting parameters
- `solverParams` - Least squares solver parameters

# Callable Interface
    (params::MultiEchoIterativeParameters)(algo, acqData, layout, reconSize) -> (xdomain, subproblems)

The data of each coil, slice and repetition is a subproblem of its own, with the images of all echoes as unknown.
"""
@parameter struct MultiEchoIterativeParameters{
    RS <: Union{Nothing, NTuple{D, Int64} where D},
    AT <: AbstractArray,
    SC <: Union{Nothing, Symbol, OhMyThreads.Scheduler},
    E <: AbstractMRIRecoEncodingParameters,
    W <: AbstractMRIRecoWeightingParameters,
    S <: LeastSquaresSolverParameter
} <: AbstractIterativeRecoParameters
  reconSize::RS = nothing
  arrayType::Type{AT} = Array
  scheduler::SC = nothing
  encodingParams::E
  weightingParams::W
  solverParams::S
end

"""
    MultiEchoReconstruction{P} <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"multiEcho"`: an iterative image reconstruction which reconstructs all contrasts jointly.
Different slices and coil images are reconstructed independently. Its parameter is a
[`MultiEchoIterativeParameters`](@ref).
"""
@reconstruction mutable struct MultiEchoReconstruction{P <: MultiEchoIterativeParameters} <: AbstractIterativeMRIRecoAlgorithm
  @parameter parameter::P
end

numimages(::MultiEchoReconstruction, acqData::AcquisitionData) = numContrasts(acqData)

(ep::EncodingParameters)(::MultiEchoReconstruction, acqData::AcquisitionData, reconSize::NTuple, slice::Int, S) =
  encodingOp_multiEcho(acqData, reconSize; slice, buildEncodingParams(ep, S)...)

# one operator for all contrasts per slice
(ep::CustomEncodingParameters)(::MultiEchoReconstruction, acqData, reconSize, slice::Int, S, args...) =
  ep.encodingOps[slice]

function (params::MultiEchoIterativeParameters)(algo::MultiEchoReconstruction, acqData::AcquisitionData,
                                                ::MultiSlice, reconSize::NTuple)
  numChan = numChannels(acqData)
  # the data of a coil hold the samples of all echoes, echo after echo
  weights = reduce(vcat, params.weightingParams(acqData, reconSize))
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    S = @storage
    w = tostorage(S, weights)
    E = ProdOp(WeightingOp(eltype(S); weights = w), params.encodingParams(algo, acqData, reconSize, z, S))
    @separate coil in 1:numChan
    b = tostorage(S, multiEchoData(acqData, coil, z; rep = repetition)) .* w
    DataTerm(A = E, AHA = normalOperator(E; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; coils = numChan), subproblems
end

function (params::MultiEchoIterativeParameters)(algo::MultiEchoReconstruction, acqData::AcquisitionData,
                                                ::Volume, reconSize::NTuple)
  numChan = numChannels(acqData)
  weights = reduce(vcat, params.weightingParams(acqData, reconSize))
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    S = @storage
    w = tostorage(S, weights)
    E = ProdOp(WeightingOp(eltype(S); weights = w), params.encodingParams(algo, acqData, reconSize, 1, S))
    @separate coil in 1:numChan
    b = tostorage(S, multiEchoData(acqData, coil, 1; rep = repetition)) .* w
    DataTerm(A = E, AHA = normalOperator(E; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize; coils = numChan), subproblems
end
