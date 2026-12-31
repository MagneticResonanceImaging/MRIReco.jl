export AbstractMRIRecoWeightingParameters
export DensityWeightingParameters, UniformWeightingParameters, CustomWeightingParameters

"""
    AbstractMRIRecoWeightingParameters <: AbstractMRIRecoParameters

Abstract base type for weighting parameters used in MRI reconstruction.
Subtypes define how weights are computed for the reconstruction. The iterative reconstructions multiply the encoding
operator and the data by them, so they take the place of the square roots of the density compensation factors.

# Required Callable Interface
    (wp::AbstractMRIRecoWeightingParameters)(acqData::AcquisitionData, reconSize::NTuple)

A subtype must implement this method: the weights of `acqData` for an image of size `reconSize`.

# Returns
- One weight vector per contrast with one weight per sample, the same for all coils, complex and in the precision of
  the data, in the form that [`samplingDensity`](@ref) returns. The reconstruction moves them to its storage and
  arranges them for its subproblems.
"""
abstract type AbstractMRIRecoWeightingParameters <: AbstractMRIRecoParameters end

"""
    DensityWeightingParameters <: AbstractMRIRecoWeightingParameters

Weighting parameters that compute density compensation weights from the acquisition data.

# Description
Uses the trajectory information in the acquisition data to compute appropriate
density compensation weights. This is the default weighting scheme for most
reconstructions.

# Callable Interface
    (wp::DensityWeightingParameters)(acqData, reconSize)

# Returns
- `Vector{Vector{Complex{T}}}` - One weight vector per contrast, from [`samplingDensity`](@ref)
"""
@parameter struct DensityWeightingParameters <: AbstractMRIRecoWeightingParameters
end

"""
    UniformWeightingParameters <: AbstractMRIRecoWeightingParameters

Weighting parameters that use uniform weights for all k-space samples.

# Description
Assigns the uniform weight `1/sqrt(prod(reconSize))` to each k-space sample.

# Callable Interface
    (wp::UniformWeightingParameters)(acqData, reconSize)

# Returns
- `Vector{Vector{Complex{T}}}` - One weight vector per contrast
"""
@parameter struct UniformWeightingParameters <: AbstractMRIRecoWeightingParameters  
end

"""
    CustomWeightingParameters{W} <: AbstractMRIRecoWeightingParameters

Weighting parameters that use user-provided custom weights.

# Type Parameters
- `W` - The type of the weights (typically `Vector{Vector{Complex{<:AbstractFloat}}}`)

# Fields
- `weights::W` - User-provided weights

# Description
Allows explicit specification of weighting vectors: a vector of vectors, one per contrast with one weight per
sample, the same for all coils, in the form that [`samplingDensity`](@ref) returns.

# Callable Interface
    (wp::CustomWeightingParameters)(acqData, reconSize)

# Returns
- The stored `weights` vector

# Validation
Weights are validated during reconstruction to ensure they match the
acquisition data structure (same number of contrasts and samples).

# Example
```julia
weights = [[1.0+0im, 2.0+0im], [3.0+0im, 4.0+0im]]
wp = CustomWeightingParameters(; weights=weights)
```
"""
@parameter struct CustomWeightingParameters{W} <: AbstractMRIRecoWeightingParameters
  "One vector per contrast with one weight per sample, in the form of `samplingDensity`."
  weights::W
end

function (wp::DensityWeightingParameters)(acqData::AcquisitionData, reconSize::NTuple)
  return samplingDensity(acqData, reconSize)
end

function (wp::UniformWeightingParameters)(acqData::AcquisitionData{T}, reconSize::NTuple) where T
  # one weight per sample, without the coils
  return [fill(Complex{T}(1 / sqrt(prod(reconSize))), size(acqData.kdata[contr], 1)) for contr in 1:numContrasts(acqData)]
end

function (wp::CustomWeightingParameters)(acqData::AcquisitionData, reconSize::NTuple)
  # Validation: check number of contrasts
  numContr_expected = numContrasts(acqData)
  numContr_provided = length(wp.weights)
  if numContr_provided != numContr_expected
    throw(DimensionMismatch("CustomWeightingParameters: expected $numContr_expected contrast weight vectors, got $numContr_provided"))
  end
  
  # Validation: check number of samples per contrast
  for (i, weight_vec) in enumerate(wp.weights)
    numSamples_expected = size(acqData.kdata[i], 1)
    numSamples_provided = length(weight_vec)
    if numSamples_provided != numSamples_expected
      throw(DimensionMismatch("CustomWeightingParameters: contrast $i expected $numSamples_expected samples, got $numSamples_provided"))
    end
  end
  
  return wp.weights
end