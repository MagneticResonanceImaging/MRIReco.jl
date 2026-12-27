# Shared presets for Cartesian FFT and non-Cartesian NFFT encoding.
function _smooth_coils!(maps, dims, passes)
  tmp = similar(maps)
  T = real(eltype(maps))
  for _ in 1:passes, d in 1:dims
    # Reflected boundaries. Do not smooth between coils or independent slices.
    n = size(maps,d)
    n == 1 && continue
    step = stride(maps,d)
    block = n*step
    @inbounds for base in 0:block:length(maps)-1, i in 0:n-1
      left = base + max(0,i-1)*step
      right = base + min(n-1,i+1)*step
      mid = base + i*step
      @simd for j in 1:step
        tmp[mid+j] = T(0.25)*(maps[left+j]+2maps[mid+j]+maps[right+j])
      end
    end
    copyto!(maps,tmp)
  end
  maps
end

"""
    coilMapsFromDirect(acq; passes=4, threshold=0.01)

Estimate relative complex receive sensitivities from the first contrast and
repetition. Smooth the direct coil images along encoded axes, then normalize
the coil vector at each voxel. Suppress signal below a fraction of peak RSS.
These maps provide a starting point for single-series reconstructions.
Use independently calibrated maps when available.
"""
function coilMapsFromDirect(acq::AcquisitionData{T,D}; passes=4, threshold=0.01) where {T,D}
  passes isa Integer && passes >= 0 || throw(ArgumentError("Expected nonnegative smoothing passes"))
  0 <= threshold < 1 || throw(ArgumentError("Invalid sensitivity threshold"))
  direct = reconstruction(acq, Dict{Symbol,Any}(:reco=>"direct"))
  maps = parent(direct)[:,:,:,1,:,1]
  _smooth_coils!(maps,D,passes)
  rss = sqrt.(sum(abs2,maps;dims=4))
  peak = maximum(rss)
  isfinite(peak) && peak > 0 || throw(ArgumentError("No usable calibration signal"))
  cutoff = T(threshold)*peak
  for c in Base.axes(maps,4)
    m = selectdim(maps,4,c)
    s = dropdims(rss;dims=4)
    @. m = ifelse(s > cutoff,m / max(s,floatmin(T)),zero(Complex{T}))
  end
  maps
end

export coilMapsFromDirect

"""
    reconstruction(acq, method::Symbol; senseMaps=nothing, λ=nothing,
                   iterations=10, iterationsCG=4, iterationsTV=10)

Reconstruct Cartesian or non-Cartesian data with `:rss` (root sum of squares),
`:sense` (CG-SENSE with L2 regularization) or `:cs` (multicoil ADMM with total
variation on the encoded grid). The output has a singleton coil dimension.
RSS is real. SENSE and CS return complex images. For iterative methods pass
complex sensitivity maps in x, y, z or slice, coil order or use the default
`coilMapsFromDirect` estimate. The default L2 weight is 0.001 and the default
TV weight is 0.01 with measurement-based normalization. Tune these values
for the acquisition. Iterations are upper bounds.
"""
function reconstruction(acq::AcquisitionData{T,D}, method::Symbol; senseMaps=nothing,
                        λ=nothing, iterations=10, iterationsCG=4, iterationsTV=10) where {T,D}
  if method == :rss
    isnothing(senseMaps) && isnothing(λ) || throw(ArgumentError("RSS does not use maps or regularization"))
    img = reconstruction(acq,Dict{Symbol,Any}(:reco=>"direct"))
    return AxisArray(sqrt.(sum(abs2,parent(img);dims=5)), AxisArrays.axes(img)[1:4]...,
                     Axis{:coils}(1:1),AxisArrays.axes(img)[6])
  end
  method in (:sense,:cs) || throw(ArgumentError("Expected :rss, :sense or :cs"))
  weight = isnothing(λ) ? (method == :sense ? 0.001 : 0.01) : λ
  isfinite(weight) && weight >= 0 || throw(ArgumentError("Invalid regularization weight"))
  maps = isnothing(senseMaps) ? coilMapsFromDirect(acq) : senseMaps
  shape = (volumeSize(encodingSize(acq),numSlices(acq))...,numChannels(acq))
  size(maps)==shape || throw(DimensionMismatch("Expected sensitivity maps of size $shape"))
  eltype(maps)==Complex{T} && all(isfinite,maps) || throw(ArgumentError("Invalid sensitivity maps"))
  p = Dict{Symbol,Any}(:reco=>"multiCoil", :senseMaps=>maps, :iterations=>iterations)
  if method == :sense
    p[:solver] = CGNR
    p[:reg] = L2Regularization(T(weight))
  else
    p[:solver] = ADMM
    p[:iterationsCG] = iterationsCG
    p[:normalizeReg] = MeasurementBasedNormalization()
    p[:reg] = TVRegularization(T(weight);shape=encodingSize(acq),iterationsTV=iterationsTV)
  end
  reconstruction(acq,p)
end
