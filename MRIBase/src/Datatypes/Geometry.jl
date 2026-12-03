export AcquisitionGeometry, acquisitionGeometry

"""
    AcquisitionGeometry(space, positions, read_dir, phase_dir, slice_dir; slicethickness=0.0)

Where the slices of an acquisition lie, one entry per slice in the order of the slices of the k-space data:

* `space` - the space of the coordinates, a `TomoImages.AbstractSpace`; data read from MRD (ISMRMRD) files lies in
  `LPS()`, the patient coordinates of the format
* `positions` - the center of the excited volume of each slice, in mm
* `read_dir`, `phase_dir`, `slice_dir` - the directions of the readout, the phase encoding and the slice (or second
  phase) encoding of each slice, as unit vectors in `space`
* `slicethickness` - the thickness of the slices of a two-dimensional acquisition in mm, or `0.0` if it is not
  given

A three-dimensional acquisition has one slice, its position is the center of the volume.
"""
struct AcquisitionGeometry{S<:AbstractSpace}
  space::S
  positions::Vector{NTuple{3,Float64}}
  read_dir::Vector{NTuple{3,Float64}}
  phase_dir::Vector{NTuple{3,Float64}}
  slice_dir::Vector{NTuple{3,Float64}}
  slicethickness::Float64

  function AcquisitionGeometry(space::S, positions, read_dir, phase_dir, slice_dir;
                               slicethickness=0.0) where {S<:AbstractSpace}
    n = length(positions)
    n > 0 || throw(ArgumentError("an acquisition geometry needs at least one slice"))
    all(==(n), length.((read_dir, phase_dir, slice_dir))) ||
      throw(ArgumentError("positions and directions need one entry per slice, got $(length(positions)), " *
                          "$(length(read_dir)), $(length(phase_dir)) and $(length(slice_dir))"))
    tup(v) = NTuple{3,Float64}(Tuple(v))
    new{S}(space, tup.(positions), tup.(read_dir), tup.(phase_dir), tup.(slice_dir), Float64(slicethickness))
  end
end

Base.:(==)(a::AcquisitionGeometry, b::AcquisitionGeometry) =
  a.space == b.space && a.positions == b.positions && a.read_dir == b.read_dir && a.phase_dir == b.phase_dir &&
  a.slice_dir == b.slice_dir && a.slicethickness == b.slicethickness

"""
    acquisitionGeometry(acq::AcquisitionData)

returns the [`AcquisitionGeometry`](@ref) of `acq`, or `nothing` if the data does not say where its slices lie.
"""
acquisitionGeometry(acq) = acq.geometry
