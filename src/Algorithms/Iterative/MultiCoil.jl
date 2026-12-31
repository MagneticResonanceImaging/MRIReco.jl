export MultiCoilReconstruction

"""
    MultiCoilReconstruction <: AbstractIterativeMRIRecoAlgorithm

The reconstruction type `"multiCoil"`: a SENSE-type iterative image reconstruction. Different slices and contrasts
are reconstructed independently.

# Fields
- `reconSize` - Size of the image (default: `nothing`, the encoding size)
- `arrayType` - Array type of the reconstruction (default: `Array`)
- `scheduler` - Scheduler of the subproblems that run in parallel, see [`AbstractIterativeMRIRecoAlgorithm`](@ref)
  (default: `nothing`)
- `encodingParams` - Encoding operator parameters
- `weightingParams` - Sampling weighting parameters
- `solverParams` - Least squares solver parameters
- `coilParams` - Coil sensitivity and noise decorrelation parameters
"""
@reconstruction struct MultiCoilReconstruction{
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

(ep::EncodingParameters)(::Type{<:MultiCoilReconstruction}, acqData::AcquisitionData, reconSize::NTuple, slice::Int, S,
                         senseMaps) =
  encodingOps_parallel(acqData, reconSize, senseMaps; slice, buildEncodingParams(ep, S)...)

function iterativeProblem(algo::MultiCoilReconstruction, acqData::AcquisitionData, layout::MultiSlice,
                          reconSize::NTuple)
  numChan = numChannels(acqData)
  L_inv, senseMaps = algo.coilParams(acqData, algo.arrayType; layout.red3d)
  weights = algo.weightingParams(acqData, reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    S = @storage
    E = algo.encodingParams(algo, acqData, reconSize, z, S, senseMaps)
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

function iterativeProblem(algo::MultiCoilReconstruction, acqData::AcquisitionData, ::Volume,
                          reconSize::NTuple)
  numChan = numChannels(acqData)
  L_inv, senseMaps = algo.coilParams(acqData, algo.arrayType)
  weights = algo.weightingParams(acqData, reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    S = @storage
    E = algo.encodingParams(algo, acqData, reconSize, 1, S, senseMaps)
    @separate echo in 1:numContrasts(acqData)
    w = tostorage(S, weights[echo])
    A = ProdOp(WeightingOp(eltype(S); weights = w, rep = numChan), E[echo])
    b = decorrelate(tostorage(S, multiCoilData(acqData, echo, 1; rep = repetition)) .* repeat(w, numChan), L_inv,
                    numChan)
    DataTerm(A = A, AHA = normalOperator(A; normalOpParams(S)...), b = b)
  end
  return iterativeDomain(acqData, reconSize), subproblems
end

postprocess(::MultiCoilReconstruction, acqData::AcquisitionData, image::Tomograms.AbstractTomogram) =
  shutter!(image, acqData)
