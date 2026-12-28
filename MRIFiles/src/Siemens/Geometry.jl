"""
    siemensRadialNodes(file::SiemensFile, angles; measurement=nothing, rate, origin=0)
    siemensRadialNodes(angles, radii)
    siemensRadialNodes(angles; samples, dwell, delay, ramp, flat, down, rate, origin=0)

The file form reads mode 2 trapezoid timing from the Siemens header in microseconds.
Provide verified angles and peak rate for the selected protocol.

Generate 2D radial coordinates in acquisition order. Angles are radians, radii are
cycles per pixel. The keyword form integrates a trapezoidal gradient with peak
`rate` in cycles/pixel/second. All times are seconds. `delay` starts the first
ADC interval relative to ramp onset. Samples are taken at interval midpoints.
"""
function siemensRadialNodes(angles::AbstractVector, radii::AbstractVector)
  _require(!isempty(angles) && !isempty(radii) && all(isfinite,angles) &&
           all(isfinite,radii), "Invalid radial geometry")
  directions = hcat(cos.(angles),sin.(angles))'
  Float32.(repeat(directions,inner=(1,length(radii))) .* repeat(collect(radii),length(angles))')
end

function siemensRadialNodes(f::SiemensFile, angles::AbstractVector; measurement=nothing, rate, origin=0)
  open(f.filename) do io
    x = selected_index(io,measurement)
    d = x.meta.fields
    _require(length(angles)==length(x.offsets) && !isempty(angles),"Expected one angle per profile")
    _require(get(d,"alRegridMode",0)==2, "Expected trapezoidal regrid mode 2")
    field(k) = get(d,k) do
      throw(ArgumentError("Missing Siemens timing field $k"))
    end
    n = Int(field("alRegridDestSamples"))
    _require(n > 0 && all(pos -> ltoh(read(seek(io,pos+48),UInt16))==n,x.offsets),
             "Regrid and raw sample counts differ")
    siemensRadialNodes(angles; samples=n, dwell=field("aflRegridADCDuration")*1e-6/n,
      delay=field("alRegridDelaySamplesTime")*1e-6, ramp=field("alRegridRampupTime")*1e-6,
      flat=field("alRegridFlattopTime")*1e-6, down=field("alRegridRampdownTime")*1e-6,
      rate=rate, origin=origin)
  end
end

function siemensRadialNodes(angles; samples, dwell, delay, ramp, flat, down, rate, origin=0)
  _require(samples isa Integer && samples > 0 && dwell > 0 &&
    min(delay,ramp,flat,down) >= 0 && delay+(samples-0.5)*dwell <= ramp+flat+down,
    "ADC outside gradient")
  function radius(t)
    a = min(t,ramp)
    b = clamp(t-ramp,0,flat)
    c = clamp(t-ramp-flat,0,down)
    origin + rate*((ramp==0 ? 0 : a^2/(2ramp)) + b + c - (down==0 ? 0 : c^2/(2down)))
  end
  siemensRadialNodes(angles,[radius(delay+(i-0.5)*dwell) for i in 1:samples])
end

"""
    RawAcquisitionData(f::SiemensFile; measurement=nothing, trajectory=:auto,
                       encodedSize=nothing, encodedFOV=nothing, reader=:twix)

Convert a single VD/VE image series to MRIBase profiles. For custom 2D
trajectories supply a 2 × (samples * profiles) matrix in cycles/pixel,
`encodedSize=(nx,ny)` and `encodedFOV=(fx,fy,fz)` in mm. Cartesian conversion
uses Siemens center counters and retains readout oversampling.
"""
function MRIBase.RawAcquisitionData(f::SiemensFile; measurement=nothing, trajectory=:auto,
                                    encodedSize=nothing, encodedFOV=nothing, reader=:twix)
  x = readRawSiemens(f;measurement=measurement,reader=reader)
  _siemens_raw(x,trajectory,encodedSize,encodedFOV)
end

function _siemens_raw(x,trajectory,encodedSize,encodedFOV)
  ps = x.profiles
  ns,nc = size(ps[1].data)
  d = x.metadata.fields
  field(k) = get(d,k) do
    throw(ArgumentError("Missing Siemens geometry field $k"))
  end
  custom = trajectory isa AbstractMatrix
  if custom
    _require(size(trajectory)==(2,ns*length(ps)) && eltype(trajectory)<:Real &&
      all(t -> isfinite(t) && abs(t)<=0.5,trajectory),"Expected normalized 2D ADC nodes")
    _require(!isnothing(encodedSize) && length(encodedSize)==2 && !isnothing(encodedFOV),
      "Supply 2D encodedSize and encodedFOV in mm")
    dims = (encodedSize...,1)
    for (j,p) in enumerate(ps)
      h = p.head
      _require(all(iszero,(h.idx.phase,h.idx.set,h.idx.slice,h.idx.contrast,h.idx.repetition,h.idx.average,
                          h.discard_pre,h.discard_post,h.flags)), "Unsupported custom grouping or reversal")
      p.traj = Float32.(trajectory[:,(j-1)*ns+1:j*ns])
      h.trajectory_dimensions = 2
    end
  else
    _require(trajectory === :auto && !x.metadata.pulseq && !x.metadata.regrid &&
      get(d,"sKSpace.ucTrajectory",0)==1,"Provide explicit ADC nodes for unknown or non-Cartesian geometry")
    os = get(d,"ReadoutOversamplingFactor",1.0)
    # 2D protocols can carry unused slab defaults in lPartitions.
    planar = get(d,"sKSpace.ucDimension",0)==2
    partitions = planar ? 1 : Int(get(d,"sKSpace.lPartitions",1))
    dims = isnothing(encodedSize) ?
      (Int(field("sKSpace.lBaseResolution")*os),Int(field("sKSpace.lPhaseEncodingLines")),
       partitions) : Tuple(encodedSize)
    _require(length(dims)==3,"Expected three Cartesian dimensions")
    if isnothing(encodedFOV)
      slice = "sSliceArray.asSlice[0]."
      encodedFOV = (field(slice*"dReadoutFOV")*os,field(slice*"dPhaseFOV"),
        field(slice*"dThickness")*(planar ? 1 : 1+get(d,"sKSpace.dSliceOversamplingForDialog",0)))
    end
    seen = Set{Tuple{Int,Int}}()
    for (p,(cy,cz)) in zip(ps,x.centers)
      h = p.head
      c = h.idx
      _require(all(iszero,(c.slice,c.contrast,c.repetition,c.average,c.phase,c.set)),
        "Select a single Cartesian series")
      y = Int(c.kspace_encode_step_1) + dims[2]÷2 - cy
      z = Int(c.kspace_encode_step_2) + dims[3]÷2 - cz
      start = dims[1]÷2 - h.center_sample
      _require(0 <= y < dims[2] && 0 <= z < dims[3] &&
        start+h.discard_pre >= 0 && start+ns-h.discard_post <= dims[1],
        "Readout outside encoded grid")
      _require(!((y,z) in seen),"Duplicate phase encoding. Check trajectory or grouping")
      push!(seen,(y,z))
      c.kspace_encode_step_1 = y
      c.kspace_encode_step_2 = z
    end
  end
  _require(all(i -> i isa Integer && i > 0,dims) && length(encodedFOV)==3 &&
           all(x -> isfinite(x) && x > 0,encodedFOV),"Invalid encoded geometry")
  params = minimalHeader(dims,Tuple(Float64.(encodedFOV));
    tr_name=custom ? "custom" : "cartesian",numChannels=nc)
  params["siemensTrajectorySource"] = custom ? "supplied" : "cartesian-header"
  params["siemensChannelIDs"] = x.channel_ids
  RawAcquisitionData(params,ps)
end
