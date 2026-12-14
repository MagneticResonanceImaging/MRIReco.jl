export imageGeometry, imageDomain

"""
    makeImage(I::AbstractArray{Complex{T},6}, acqData::AcquisitionData)

returns the reconstruction `I` as a `Tomograms.Tomogram` on [`imageDomain`](@ref)`(acqData, size(I))`.
"""
makeImage(I::AbstractArray{Complex{T},6}, acqData::AcquisitionData{T}) where {T} =
  Tomograms.Tomogram(I, imageDomain(acqData, size(I)))

"""
    imageDomain(acqData::AcquisitionData, sz::NTuple{6,Int}; echotimes = true)

the domain of an image of size `sz` reconstructed from `acqData`, with the dimensions `x`, `y`, `z` (the grid of
[`imageGeometry`](@ref)), `echo`, `coil` and `repetition`. The echo dimension holds the echo times of the
trajectories in ms if `echotimes` is true, it has one entry per contrast and the echo times are positive (0 is the
default of a trajectory, not given) and increase; otherwise it, like the coil and the repetition dimensions, holds the
indices. An image whose echo dimension holds other images than the contrasts, such as the coefficients of a subspace
basis, has `echotimes = false`.
"""
function imageDomain(acqData::AcquisitionData, sz::NTuple{6,Int}; echotimes::Bool = true)
  geom = imageGeometry(acqData, sz[1:3])
  TE = [Float64(echoTime(trajectory(acqData, c))) for c in 1:numContrasts(acqData)]
  echo = echotimes && length(TE) == sz[4] && all(>(0), TE) && all(>(0), diff(TE)) ? Tomograms.NumericAxis(1000 .* TE; unit="ms") :
         Base.OneTo(sz[4])
  axes = (x=Tomograms.GridAxis(1), y=Tomograms.GridAxis(2), z=Tomograms.GridAxis(3), echo=echo,
          coil=Base.OneTo(sz[5]), repetition=Base.OneTo(sz[6]))
  return Tomograms.ImageDomain(geom; axes)
end

"""
    imageGeometry(acqData::AcquisitionData, sz::NTuple{3,Int})

the grid of an image of size `sz` reconstructed from `acqData`: the first two index axes are the readout and the
phase encoding, the third the slices of two-dimensional data or the second phase encoding of three-dimensional
data. The spacing is the field of view divided by the image size; along the slices of two-dimensional data, it is
the distance between the slices.

If `acqData` has an [`AcquisitionGeometry`](@ref), the grid lies in its space: the center of the field of view
(index `n ÷ 2 + 1` along an axis of `n` voxels, the center of the FFT) lies at the position of the slice, and the
index axes point along the readout, phase encoding and slice directions. The voxel size along the slices of
two-dimensional data is the slice thickness of the geometry, else the third entry of the field of view.

Otherwise, and with a warning if the slices do not lie on one grid (different orientations, slices not evenly
spaced along their normal), the grid lies in `DefaultSpace()` with its first voxel at the origin and the index axes
along the axes of the space; the spacing along the slices of two-dimensional data is then the third entry of the
field of view. An axis without a field of view gets the spacing 1 (0 if it has one voxel).
"""
function imageGeometry(acqData::AcquisitionData{T,D}, sz::NTuple{3,Int}) where {T,D}
  fov = fieldOfView(acqData)
  # the field of view along the slices of 2D data is the thickness of one slice
  extent = ntuple(k -> D == 2 && k == 3 ? fov[3] * sz[3] : fov[k], 3)
  sp = ntuple(k -> extent[k] > 0 ? extent[k] / sz[k] : (sz[k] == 1 ? 0.0 : 1.0), 3)
  g = acquisitionGeometry(acqData)
  if g !== nothing && all(k -> fov[k] > 0, 1:D)
    geom = placedGeometry(g, sp, sz, D, fov[3])
    geom === nothing || return geom
  end
  return Tomograms.GridGeometry(sz; spacing=sp, origin=(0.0, 0.0, 0.0))
end

# the grid in the space of `g`, or `nothing` (with a warning) if the slices do not lie on one grid
function placedGeometry(g::AcquisitionGeometry, sp, sz, D, fovz)
  nSl = length(g.positions)
  same(a, b) = all(isapprox.(a, b; atol=1e-4))
  r, p, s = g.read_dir[1], g.phase_dir[1], g.slice_dir[1]
  if !all(j -> same(g.read_dir[j], r) && same(g.phase_dir[j], p) && same(g.slice_dir[j], s), 1:nSl)
    @warn "the slices have different orientations and do not lie on one grid; the image is placed as without " *
          "a geometry, in DefaultSpace"
    return nothing
  end
  dirs = [collect(r) collect(p) collect(s)]
  spacing, voxelsize = collect(sp), collect(sp)
  if D == 2
    # the slices: their distance along the slice direction, the thickness as voxel size
    pos = [collect(x) for x in g.positions]
    d = [dot(x - pos[1], collect(s)) for x in pos]
    step = nSl > 1 ? d[2] : 0.0
    onegrid = all(j -> isapprox(pos[j], pos[1] + d[j] * collect(s); atol=1e-3) &&
                       isapprox(d[j], (j - 1) * step; atol=1e-3), 1:nSl) && (nSl == 1 || abs(step) > 1e-3)
    if !onegrid
      @warn "the slices are not evenly spaced along their normal and do not lie on one grid; the image is placed " *
            "as without a geometry, in DefaultSpace"
      return nothing
    end
    step < 0 && (dirs[:, 3] .*= -1)
    spacing[3] = abs(step)
    voxelsize[3] = g.slicethickness > 0 ? g.slicethickness : fovz > 0 ? fovz : abs(step)
  end
  # the center of the field of view lies at index n ÷ 2 + 1 of the in-plane axes (and of the 3D axes)
  center = collect(g.positions[1])
  for k in 1:D
    center -= (sz[k] ÷ 2) * spacing[k] * dirs[:, k]
  end
  return Tomograms.GridGeometry(sz; spacing, voxelsize, origin=center, direction=dirs, space=g.space)
end
