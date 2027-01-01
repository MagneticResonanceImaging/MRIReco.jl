export AbstractMRIRecoEncodingParameters
export EncodingParameters, CustomEncodingParameters, SubspaceEncodingParameters

"""
    AbstractMRIRecoEncodingParameters <: AbstractMRIRecoParameters

Abstract base type for encoding operator parameters used in MRI reconstruction.
"""
abstract type AbstractMRIRecoEncodingParameters <: AbstractMRIRecoParameters end

"""
    EncodingParameters{C} <: AbstractMRIRecoEncodingParameters

Parameters for computing encoding operators from acquisition data.

# Type Parameters
- `C` - Type of `correctionMap`, an `AbstractArray{<:Complex}` or `Nothing`

# Fields
All fields are `nothing` by default, and the operator then uses its own default given below.
- `correctionMap::C` - Complex correction map `z` of two-dimensional data for off-resonance and relaxation, in the
  precision of the data, see [Correct Off-Resonance](@ref correct-off-resonance) (default: none)
- `method::Union{String, Nothing}` - Approximation of `exp(-z t)`, where `t` is the sampling time, for a map that
  varies within each slice and sampling times that are not all equal: `"nfft"`, `"leastsquare"`, `"hist"`, which
  works for a map with only an off-resonance part, or `"svd"`, which works for double-precision data, a map with a
  spatially varying off-resonance part and profiles with the same sampling times and about ten or more samples per
  term (default: `"nfft"`), see [`FieldmapNFFTOp`](@ref)
- `toeplitz::Union{Bool, Nothing}` - Whether the normal operator uses the Toeplitz approach (default: `false`)
- `oversamplingFactor::Union{Float64, Nothing}` - NFFT oversampling factor (default: 1.25)
- `kernelSize::Union{Int, Nothing}` - NFFT kernel size (default: 3)
- `K::Union{Int, Nothing}` - Number of terms of `"leastsquare"` and `"hist"` and maximum number of terms of `"svd"`
  (default: 20); `"nfft"` determines the number itself
- `K_tol::Union{Float64, Nothing}` - Tolerance with which `"svd"` chooses the number of terms (default: 1e-3)

`method`, `K` and `K_tol` only take effect with a correction map, and `toeplitz`, `oversamplingFactor` and
`kernelSize` only for non-Cartesian data without a correction map.

# Callable Interface
    (ep::EncodingParameters)(algo, acqData, reconSize, slice::Int, S)
    (ep::EncodingParameters)(algo, acqData, reconSize, slice::Int, S, senseMaps)

# Returns
- The encoding operators of the given slice of `acqData` for an image of size `reconSize`, built for the storage
  type `S`: one per contrast for the reconstructions that treat the contrasts separately, and otherwise one for all
  contrasts. The second form, used by the reconstructions with coil sensitivities, includes the sensitivities. Each
  reconstruction type implements the method it uses, dispatching on `algo`.

# Example
```julia
ep = EncodingParameters()

# With a correction map
ep = EncodingParameters(; correctionMap = cmap, method = "leastsquare", K = 10)
```
"""
@parameter struct EncodingParameters{C <: Union{AbstractArray{<:Complex}, Nothing}} <: AbstractMRIRecoEncodingParameters
  "Complex map of the off-resonance and the relaxation of each voxel, for two-dimensional data."
  correctionMap::C = nothing
  "Approximation of the correction, `\"nfft\"` if not given."
  method::Union{String, Nothing} = nothing
  "Faster iterations for non-Cartesian data, without a correction map."
  toeplitz::Union{Bool, Nothing} = nothing
  "Size of the grid of the NFFT relative to the image, 1.25 if not given. Larger values are more accurate and slower."
  oversamplingFactor::Union{Float64, Nothing} = nothing
  "Width of the interpolation of the NFFT in grid points, 3 if not given. Larger values are more accurate and slower."
  kernelSize::Union{Int, Nothing} = nothing
  "Number of terms of the approximation, 20 if not given. More terms are more accurate and slower."
  K::Union{Int, Nothing} = nothing
  "Tolerance with which `\"svd\"` chooses the number of terms, 1e-3 if not given."
  K_tol::Union{Float64, Nothing} = nothing
end

"""
    CustomEncodingParameters{E} <: AbstractMRIRecoEncodingParameters

Parameters with user-provided encoding operators.

# Type Parameters
- `E` - The type of the encoding operators

# Fields
- `encodingOps::E` - Pre-computed encoding operators of `"standard"` and `"multiCoil"` as a matrix with one row per
  contrast and one column per slice; of `"multiEcho"` and `"multiCoilMultiEcho"`, which encode all contrasts with
  one operator, as a vector with one operator per slice. For `"multiCoil"` and `"multiCoilMultiEcho"`, the
  operators include the coil sensitivities, like those of [`encodingOps_parallel`](@ref), and the reconstruction
  still needs its [`CoilParameters`](@ref); with `noiseData`, it decorrelates the data but not these operators.

# Callable Interface
    (ep::CustomEncodingParameters)(algo, acqData, reconSize, slice::Int, S, args...)

# Returns
- The encoding operators of the given slice: `encodingOps[:, slice]`, or for the reconstructions with one operator
  for all contrasts, `encodingOps[slice]`

# Example
```julia
ep = CustomEncodingParameters(; encodingOps=myEncodingOps)
```
"""
@parameter struct CustomEncodingParameters{E} <: AbstractMRIRecoEncodingParameters
  "The encoding operators."
  encodingOps::E
end

function buildEncodingParams(ep::EncodingParameters, S)
  kwargs = (; S = S, copyOpsFn = copyOpsFn(S))
  
  !isnothing(ep.method) && (kwargs = merge(kwargs, (; method = ep.method)))
  !isnothing(ep.toeplitz) && (kwargs = merge(kwargs, (; toeplitz = ep.toeplitz)))
  !isnothing(ep.oversamplingFactor) && (kwargs = merge(kwargs, (; oversamplingFactor = ep.oversamplingFactor)))
  !isnothing(ep.kernelSize) && (kwargs = merge(kwargs, (; kernelSize = ep.kernelSize)))
  !isnothing(ep.K) && (kwargs = merge(kwargs, (; K = ep.K)))
  !isnothing(ep.K_tol) && (kwargs = merge(kwargs, (; K_tol = ep.K_tol)))
  !isnothing(ep.correctionMap) && (kwargs = merge(kwargs, (; correctionMap = ep.correctionMap)))
  
  return kwargs
end

function (ep::EncodingParameters)(::Type{<:AbstractMRIRecoAlgorithm}, acqData::AcquisitionData, reconSize::NTuple,
                                  slice::Int, S)
  return encodingOps_simple(acqData, reconSize; slice, buildEncodingParams(ep, S)...)
end

(ep::CustomEncodingParameters)(::Type{<:AbstractMRIRecoAlgorithm}, acqData, reconSize, slice::Int, S, args...) =
  ep.encodingOps[:, slice]

"""
    SubspaceEncodingParameters{E, B} <: AbstractMRIRecoEncodingParameters

Encoding parameters with subspace projection for dimensionality reduction.

# Type Parameters
- `E` - The inner encoding parameters type
- `B` - The basis matrix type

# Fields
- `inner::E` - Inner encoding parameters
- `basis::B` - Subspace basis matrix with one row per contrast and one column per basis function, in the precision
  of the data

# Callable Interface
    (ep::SubspaceEncodingParameters)(algo, acqData, reconSize, slice::Int, S, args...)

# Returns
- Encoding operator of `inner` composed with a [`SubspaceOp`](@ref) of the basis

# Example
```julia
ep = SubspaceEncodingParameters(; inner=EncodingParameters(), basis=basisMatrix)
```
"""
@parameter struct SubspaceEncodingParameters{
    E <: AbstractMRIRecoEncodingParameters,
    B <: AbstractMatrix
} <: AbstractMRIRecoEncodingParameters
  inner::E
  "Temporal basis as a matrix with one row per contrast and one column per basis function."
  basis::B
end

function (ep::SubspaceEncodingParameters)(algo::Type{<:AbstractMRIRecoAlgorithm}, acqData::AcquisitionData,
                                          reconSize::NTuple, slice::Int, S, args...)
  E = ep.inner(algo, acqData, reconSize, slice, S, args...)
  # the basis in the storage of the reconstruction, so that the operator runs on its device
  basis = adapt(MRIOperators.stripParameters(S), ep.basis)
  return ProdOp(E, SubspaceOp(basis, reconSize, numContrasts(acqData)))
end