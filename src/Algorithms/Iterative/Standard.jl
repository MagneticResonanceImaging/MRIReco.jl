export StandardReconstruction
export StandardIterativeParameters

"""
    StandardIterativeParameters <: AbstractIterativeRecoParameters

Parameters of the iterative reconstruction [`StandardReconstruction`](@ref).

# Fields
- `reconSize` - Size of the image (default: `nothing`, the encoding size)
- `arrayType` - Array type of the reconstruction (default: `Array`)
- `scheduler` - Scheduler of the subproblems that run in parallel, see [`AbstractIterativeRecoParameters`](@ref)
  (default: `nothing`)
- `encodingParams` - Encoding operator parameters
- `weightingParams` - Sampling weighting parameters
- `solverParams` - Least squares solver parameters

# Callable Interface
    (params::StandardIterativeParameters)(algo, acqData, layout, reconSize) -> (xdomain, subproblems)
    (params::StandardIterativeParameters)(algo, acqData, image) -> image

The data of each coil, contrast, slice and repetition is a subproblem of its own. The second method sets the
values outside the field of view of circular trajectories to zero.
"""
@parameter struct StandardIterativeParameters{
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
    StandardReconstruction{P} <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"standard"`: an iterative image reconstruction which reconstructs the data of all coils,
contrasts and slices independently. Its parameter is a [`StandardIterativeParameters`](@ref).
"""
@reconstruction mutable struct StandardReconstruction{P <: StandardIterativeParameters} <: AbstractIterativeMRIRecoAlgorithm
  @parameter parameter::P
end

function (params::StandardIterativeParameters)(algo::StandardReconstruction, acqData::AcquisitionData,
                                               ::MultiSlice, reconSize::NTuple)
  numContr, numChan = numContrasts(acqData), numChannels(acqData)
  weights = params.weightingParams(acqData, reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    S = @storage
    F = params.encodingParams(algo, acqData, reconSize, z, S)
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

function (params::StandardIterativeParameters)(algo::StandardReconstruction, acqData::AcquisitionData,
                                               ::Volume, reconSize::NTuple)
  numContr, numChan = numContrasts(acqData), numChannels(acqData)
  weights = params.weightingParams(acqData, reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    S = @storage
    F = params.encodingParams(algo, acqData, reconSize, 1, S)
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

(params::StandardIterativeParameters)(algo::StandardReconstruction, acqData::AcquisitionData,
                                      image::Tomograms.AbstractTomogram) = shutter!(image, acqData)
