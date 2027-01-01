export DirectMRIReco

"""
    DirectMRIReco{S, C, W, arrT} <: AbstractDirectMRIRecoAlgorithm

The reconstruction type `"direct"`: a direct image reconstruction which applies the adjoint of the encoding operator
to the density-compensated k-space data.

# Fields
- `reconSize::S` - Size of the image to reconstruct (default: `nothing`, the encoding size)
- `cmap::C` - Complex correction map of two-dimensional data for off-resonance and relaxation, in the precision of
  the data, always approximated with `"nfft"`, which works for a map that varies within each slice and sampling
  times that are not all equal (default: `nothing`); the form names it `correctionMap`
- `weights::W` - Has to stay `nothing`: the reconstruction then weights the data with the density compensation
  factors, the squares of the weights from [`samplingDensity`](@ref)
- `arrayType::Type{arrT}` - Array type of the reconstruction (default: `Array`)
"""
@reconstruction struct DirectMRIReco{
    S <: Union{Nothing, NTuple{D, Int64} where D},   # User supplied or default recon size
    C <: Union{Nothing, <:AbstractArray{<:Complex}}, # User supplied or no correction map
    W <: Union{Nothing, <:AbstractArray{<:Complex}}, # User supplied or sampling density
    arrT                                             # Array type
  } <: AbstractDirectMRIRecoAlgorithm
  "The size of the image. The encoding size of the data if not given."
  reconSize::S = nothing
  "Complex map of the off-resonance and the relaxation of each voxel, for two-dimensional data."
  cmap::C = nothing
  weights::W = nothing
  "The array type of the device, such as `CuArray` for an NVIDIA GPU."
  arrayType::Type{arrT} = Array
end

function AbstractImageReconstruction.perform(algo::DirectMRIReco, acqData::AcquisitionData{T}) where T
  (; arrayType) = algo
  reconSize = something(algo.reconSize, encodingSize(acqData))
  encDims = ndims(trajectory(acqData))
  if encDims != length(reconSize)
    error("reco-dimensionality $(length(reconSize)) and encoding-dimensionality $(encDims) do not match")
  end

  numContr, numChan = numContrasts(acqData), numChannels(acqData)
  numSl, numRep = numSlices(acqData), numRepetitions(acqData)
  Ireco = zeros(Complex{T}, prod(reconSize), numSl, numContr, numChan, numRep)
  correctionMap = something(algo.cmap, Complex{T}[])
  weights = isnothing(algo.weights) ? samplingDensity(acqData, reconSize) : algo.weights
  S = storagetype(arrayType, T)

  for i = 1:numSl
    F = encodingOps_simple(acqData, reconSize, slice=i, correctionMap=correctionMap, S = S)
    for k = 1:numContr
      for j = 1:numChan
        for l = 1:numRep
            kdata = arrayType(kData(acqData,k,j,i,rep=l)) .* arrayType((weights[k].^2))
            I = adjoint(F[k]) * kdata
            if isCircular( trajectory(acqData, k) )
              circularShutter!(reshape(I, reconSize), 1.0)
            end
            Ireco[:,i,k,j,l] = Array(I)
        end
      end
    end
  end

  return makeImage(reshape(Ireco, volumeSize(reconSize, numSl)..., numContr, numChan, numRep), acqData)
end
