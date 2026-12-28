export convertSiemensToMRD

# Discover scalar evidence across protocol blocks. Never retain free text or
# unrelated keys. Match semantic leaves independently of the block hierarchy.
function _collect_evidence!(evidence, text)
  assignments = r"(?m)^[ \t]*([\w.\[\]]+)[ \t]*=[ \t]*(0x[\da-fA-F]+|[-+0-9.eE]+)[ \t]*\r?$"
  scalars = r"<Param(?:Long|Double|Int)\.\"(\w+)\">\s*\{\s*(?:<Precision>\s*\d+\s+)?([-+0-9.eE]+)\s*\}"
  for pattern in (assignments,scalars), m in eachmatch(pattern,text)
    path,token = m.captures
    leaf = lowercase(last(split(path,'.')))
    name = replace(leaf,r"^(?:fl|uc|l|d)(?=base|phase|partition|readout|slice|thickness|trajectory|dimension)"=>"")
    # Saturation slabs and adjustment volumes also advertise "thickness".
    if name in ("readoutfov","phasefov","thickness")
      occursin(r"(?i)(?:^|\.)(?:as)?slice(?:\[0\])?\.",path) || continue
    end
    name == "readoutosfactor" && (name = "readoutoversamplingfactor")
    endswith(path,"asNucleusInfo[0].lFrequency") && (name = "h1resonancefrequency_hz")
    name in ("baseresolution","phaseencodinglines","partitions","dimension","trajectory",
             "readoutfov","phasefov","thickness","sliceoversamplingfordialog",
             "readoutoversamplingfactor","h1resonancefrequency_hz","aldwelltime[0]",
             "alregridmode") || continue
    v = startswith(token,"0x") ? tryparse(Int,token) : tryparse(Float64,token)
    _require(!isnothing(v) && isfinite(v),"Invalid numeric evidence for $name")
    push!(get!(evidence,name,Set{Float64}()),v)
  end
end

function _unique_value(evidence,key,default=nothing)
  values = get(evidence,key,nothing)
  isnothing(values) && return default
  _require(length(values)==1,"Conflicting $key values. Supply a verified override.")
  only(values)
end

function _dense_axis(x,axis)
  indices = Set(Int(axis==1 ? p.head.idx.kspace_encode_step_1 :
                              p.head.idx.kspace_encode_step_2) for p in x.profiles)
  n = length(indices)
  minimum(indices)==0 && maximum(indices)==n-1 && all(c -> c[axis]==n÷2,x.centers) ? n : nothing
end

function _resolve_grid(x,e,grid,fov)
  val(key,default=nothing) = _unique_value(e,key,default)
  _require(!x.metadata.pulseq && !x.metadata.regrid && val("alregridmode",0)<=1 &&
           val("trajectory")==1,"Supply verified ADC nodes for Pulseq, regridded or unknown trajectories")
  x.metadata.fields["sKSpace.ucTrajectory"] = 1
  planar = val("dimension")==2
  ns = size(first(x.profiles).data,1)
  inferred = Symbol[]
  base = isnothing(grid) || isnothing(fov) ? val("baseresolution") : nothing
  os = isnothing(grid) || isnothing(fov) ? val("readoutoversamplingfactor") : nothing
  nx,ny,nz = isnothing(grid) ? (nothing,val("phaseencodinglines"),planar ? 1 : val("partitions")) : grid
  fx,fy,fz = isnothing(fov) ? (nothing,val("phasefov"),nothing) : fov
  # Each pass fills only unknowns. A newly verified readout factor can
  # unlock both the physical extent and the encoded width on the next pass.
  while true
    before = length(inferred)
    if isnothing(fx) && !isnothing(os) && !isnothing(val("readoutfov"))
      fx = val("readoutfov")*os
      push!(inferred,:readout_fov)
    end
    if isnothing(fz) && !isnothing(val("thickness"))
      fz = val("thickness")*(planar ? 1 : 1+val("sliceoversamplingfordialog",0))
      push!(inferred,:slab_fov)
    end
    if isnothing(nx) && !isnothing(base) && !isnothing(os)
      nx = base*os
      push!(inferred,:encoded_width)
    end
    if isnothing(os) && !isnothing(base) && base>0
      if !isnothing(nx)
        os = nx/base
      elseif all(p -> p.head.center_sample==ns÷2 && p.head.discard_pre==p.head.discard_post==0,x.profiles) &&
             ns/base in (1,2)
        os = ns/base
      end
      isnothing(os) || push!(inferred,:readout_factor)
    end
    if isnothing(ny)
      ny = _dense_axis(x,1)
      isnothing(ny) || push!(inferred,:dense_lines)
    end
    if isnothing(nz)
      nz = _dense_axis(x,2)
      isnothing(nz) || push!(inferred,:dense_partitions)
    end
    length(inferred)==before && break
  end
  _require(all(!isnothing,(nx,ny,nz)),"Incomplete matrix. Supply encodedSize.")
  _require(all(!isnothing,(fx,fy,fz)),"Incomplete field of view. Supply encodedFOV in mm.")
  (nx,ny,nz),(fx,fy,fz),inferred
end

function _mrd_header!(raw,frequency,custom)
  params = raw.params
  params["H1resonanceFrequency_Hz"] = Int(frequency)
  params["reconSize"] = copy(params["encodedSize"])
  params["reconFOV"] = copy(params["encodedFOV"])
  if custom
    params["trajectory"] = "other"
    params["trajectoryDescription"] = Dict{String,Any}("identifier"=>"MRIBase.custom.2d")
    params["enc_lim_kspace_encoding_step_1"] = MRIBase.Limit(0,length(raw.profiles)-1,0)
  else
    for i in 1:2
      n = params["encodedSize"][i+1]
      params["enc_lim_kspace_encoding_step_$i"] = MRIBase.Limit(0,n-1,n÷2)
    end
  end
end

function _verify_mrd(raw,file)
  check = RawAcquisitionData(file)
  for key in ("encodedSize","encodedFOV","reconSize","reconFOV","receiverChannels","H1resonanceFrequency_Hz")
    _require(raw.params[key]==check.params[key],"MRD header mismatch for $key")
  end
  expected = raw.params["trajectory"]=="other" ? "custom" : "cartesian"
  _require(check.params["trajectory"]==expected && length(check.profiles)==length(raw.profiles),
           "MRD acquisition layout mismatch")
  for (a,b) in zip(raw.profiles,check.profiles)
    ha,hb = IOBuffer(),IOBuffer()
    write(ha,a.head)
    write(hb,b.head)
    _require(take!(ha)==take!(hb) && isequal(a.data,b.data) && isequal(a.traj,b.traj),
             "MRD profile mismatch")
  end
  AcquisitionData(check)
  nothing
end

"""
    convertSiemensToMRD(src::SiemensFile, dest::ISMRMRDFile; measurement=nothing,
        trajectory=:auto, encodedSize=nothing, encodedFOV=nothing, frequency_Hz=nothing,reader=:twix)

Write a new ISMRMRD HDF5 file for a single VD/VE image series and return a
summary. Verify every profile and build AcquisitionData before publishing.
Use a verified proton frequency in Hz if the protocol lacks it. For custom
2D trajectories supply normalized ADC nodes, a 2D grid and three FOVs in mm.
MRITwixTools is the default decoder. Choose reader=:native for the compatibility path.
The output contains sensitive raw signal. Keep it in private storage.
"""
function convertSiemensToMRD(src::SiemensFile,dest::ISMRMRDFile; measurement=nothing,
    trajectory=:auto,encodedSize=nothing,encodedFOV=nothing,frequency_Hz=nothing,reader=:twix)
  path = abspath(dest.filename)
  _require(!ispath(path) && !islink(path),"Choose a new output file")
  e = Dict{String,Set{Float64}}()
  x = _read_siemens(src,measurement,nothing,text -> _collect_evidence!(e,text),reader)
  ns,nc = size(first(x.profiles).data)
  custom = trajectory isa AbstractMatrix
  _require(custom || trajectory===:auto,"Expected :auto or a matrix of ADC nodes")
  _require(isnothing(encodedSize) || length(encodedSize)==(custom ? 2 : 3),"Invalid grid rank")
  _require(isnothing(encodedFOV) || length(encodedFOV)==3,"Expected three FOVs")
  inferred = Symbol[]
  if !custom
    encodedSize,encodedFOV,inferred = _resolve_grid(x,e,encodedSize,encodedFOV)
  end
  _require(!isnothing(encodedSize) && all(n->isinteger(n) && 1<=n<=65535,encodedSize),
           "Supply a valid encodedSize")
  freq = isnothing(frequency_Hz) ? _unique_value(e,"h1resonancefrequency_hz") : frequency_Hz
  _require(!isnothing(freq) && isinteger(freq) && 0<freq<typemax(Int),"Supply verified frequency_Hz")
  dwell = _unique_value(e,"aldwelltime[0]",0)/1000
  _require(isfinite(Float32(dwell)) && (custom ? dwell>0 : dwell>=0),"Invalid or missing ADC dwell")
  for p in x.profiles
    p.head.sample_time_us = dwell
  end
  raw = _siemens_raw(x,trajectory,Tuple(Int.(encodedSize)),encodedFOV)
  _mrd_header!(raw,freq,custom)
  mktempdir(dirname(path)) do dir
    tmp = ISMRMRDFile(joinpath(dir,"verified.h5"))
    save(tmp,raw)
    _verify_mrd(raw,tmp)
    mv(tmp.filename,path)
  end
  (; reader,profiles=length(raw.profiles),samples=ns,channels=nc,grid=Tuple(raw.params["encodedSize"]),
     fov=Tuple(raw.params["encodedFOV"]),trajectory=custom ? :supplied : :cartesian,
     inferred,frequency_source=isnothing(frequency_Hz) ? :protocol : :supplied)
end
