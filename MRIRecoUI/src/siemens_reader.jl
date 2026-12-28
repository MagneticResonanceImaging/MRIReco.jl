# Bounded stream adapter derived from MRIFiles/src/Siemens/Siemens.jl
# in the fork at 698402e6. MRIFiles 0.3.2 lacks the VD/VE reader.
module SiemensReader
import MRIFiles
const MRIBase = MRIFiles.MRIBase
using .MRIBase: Profile, AcquisitionHeader, EncodingCounters, RawAcquisitionData
const MDH_DMA_LENGTH_MASK = 0x01ffffff
const MDH_PACK_BIT_MASK = 0x02000000
const MDH_SYNCDATA = 0x00000020
const LIMIT = 4*1024^3
struct Rejected <: Exception
    reason::Symbol
end

# Prefer the shared bridge when the Siemens MRIFiles contribution is installed.
# Stock MRIFiles 0.3.2 has no raw Twix adapter.
if isdefined(MRIFiles,:TwixSignal)
    const TwixSignal = MRIFiles.TwixSignal
else
    include("TwixSignal.jl")
end

mutable struct Decoder
    path::String
    reader::Symbol
    image::Any
end
function decoder(path,reader=Symbol(get(ENV,"MRIUI_SIEMENS_READER","twix")))
    reader in (:twix,:native) || throw(Rejected(:reader))
    Decoder(path,reader,nothing)
end
function bind!(source,offsets)
    isnothing(source) && return
    source.reader===:native && return
    try
        source.image=TwixSignal.select_image(source.path,offsets)
    catch
        throw(Rejected(:reader))
    end
end

# Byte offsets below are zero-based, including unaligned fields.
_u16(b, i) = UInt16(b[i+1]) | UInt16(b[i+2]) << 8
_u32(b, i) = UInt32(_u16(b,i)) | UInt32(_u16(b,i+2)) << 16
_u64(b, i) = UInt64(_u32(b,i)) | UInt64(_u32(b,i+4)) << 32
_require(ok, msg) = ok || throw(ArgumentError(msg))

include("spatial.jl")

# Siemens VD/VE slice data starts at byte 100. As in siemens_to_ismrmrd,
# the WXYZ rotation columns are phase, read and slice, in that order.
function slice_fields(mdh)
    v=ntuple(i->reinterpret(Float32,_u32(mdh,96+4i)),7)
    all(isfinite,v) || return (;)
    q=Float64.(v[4:7])
    n=sum(abs2,q)
    abs(n-1)<1e-4 || return (;)
    w,x,y,z=q./sqrt(n)
    (;position=v[1:3],
      phase_dir=Float32.((1-2(y*y+z*z),2(x*y+w*z),2(x*z-w*y))),
      read_dir=Float32.((2(x*y-w*z),1-2(x*x+z*z),2(y*z+w*x))),
      slice_dir=Float32.((2(x*z+w*y),2(y*z-w*x),1-2(x*x+y*y))))
end

include("sampling.jl")
include("trajectory_arrays.jl")
include("numeric_signal.jl")
include("siemens_trajectory.jl")
include("trajectory_review.jl")
include("siemens_conversion.jl")
include("siemens_volume.jl")

function raid_entries(io)
  nbytes = filesize(io)
  _require(nbytes >= 8 && ltoh(read(io, UInt32)) == 0, "Expected VD/VE RAID header")
  n = Int(ltoh(read(io, UInt32)))
  _require(1 <= n <= 64 && 8+152n <= nbytes, "Invalid RAID table")
  entries = map(1:n) do j
    seek(io, 16+152*(j-1))
    offset, len = ltoh(read(io, UInt64)), ltoh(read(io, UInt64))
    _require(8+152n <= offset <= nbytes && 4 <= len <= nbytes-offset, "Invalid measurement range")
    (start=Int(offset), stop=Int(offset+len))
  end
  order = sort(entries;by=e->e.start)
  _require(all(order[j].stop<=order[j+1].start for j in 1:n-1),"Overlapping measurements")
  entries
end

function siemens_header(io, entry, evidence=nothing)
  seek(io, entry.start)
  len = Int(ltoh(read(io, UInt32)))
  _require(4 <= len <= min(64*1024^2,entry.stop-entry.start), "Invalid measurement header")
  bytes = read(io,len-4)
  # Keep only ASCII protocol fields. Never propagate free text to the result.
  for i in eachindex(bytes)
    if bytes[i] > 0x7f || bytes[i] == 0
      bytes[i] = 0x0a
    end
  end
  text = String(bytes)
  isnothing(evidence) || _collect_evidence!(evidence,text)
  fields = Dict{String,Float64}()
  for m in eachmatch(r"(?m)^[ \t]*(sKSpace\.\w+|sSliceArray\.asSlice\[0\]\.\w+|sRXSPEC\.alDwellTime\[0\]|ReadoutOversamplingFactor)\s*=\s*(0x[0-9a-fA-F]+|[-+0-9.eE]+)",text)
    key, value = m.captures
    v = startswith(value,"0x") ? tryparse(Int,value) : tryparse(Float64,value)
    length(fields)<4096 || throw(Rejected(:limits))
    isnothing(v) || get!(fields,key,v)
  end
  os = match(r"ReadoutOversamplingFactor\">\s*\{\s*([0-9.]+)",text)
  if isnothing(os)
    os = match(r"flReadoutOSFactor\">\s*\{\s*(?:<Precision>\s*\d+\s+)?([0-9.]+)",text)
  end
  isnothing(os) || (fields["ReadoutOversamplingFactor"] = parse(Float64,os[1]))
  for m in eachmatch(r"(a(?:fl|l)Regrid(?:Mode|DestSamples|ADCDuration|DelaySamplesTime|RampupTime|FlattopTime|RampdownTime))\">\s*\{\s*(?:<Precision>\s*\d+\s+)?([0-9.eE+-]+)",text)
    value = tryparse(Float64,m[2])
    isnothing(value) || get!(fields,m[1],value)
  end
  (fields=fields, pulseq=occursin(r"(?i)pulseq",text),
   regrid=get(fields,"alRegridMode",0)>1, first=entry.start+len)
end

function siemens_index(io, entry, evidence=nothing)
  meta = siemens_header(io,entry,evidence)
  offsets = Int[]
  pos = meta.first
  sync = auxiliary = 0
  mdh = Vector{UInt8}(undef,192)
  ended = pos == entry.stop
  while pos <= entry.stop-192
    read!(seek(io,pos),mdh)
    mask = _u64(mdh,40)
    if isodd(mask)
      ended = true
      break
    end
    length(offsets)+sync+auxiliary < 500_000 || throw(Rejected(:limits))
    word = _u32(mdh,0)
    dma = Int(word & MDH_DMA_LENGTH_MASK)
    _require(192 <= dma <= entry.stop-pos, "Invalid DMA length")
    if mask & MDH_SYNCDATA != 0
      sync += 1
    elseif mask & 0x0220c006 != 0 || (mask & 0x00400000 != 0 && mask & 0x00800000 == 0)
      # RT/HP feedback, phase stabilization, phase correction, noise, reference only.
      auxiliary += 1
    else
      ns, nc = Int(_u16(mdh,48)), Int(_u16(mdh,50))
      _require(word & MDH_PACK_BIT_MASK == 0 && ns*nc > 0 &&
               dma == 192+nc*(32+8ns), "Unsupported packed or inconsistent scan")
      push!(offsets,pos)
    end
    pos += dma
  end
  _require(ended,"Missing ACQEND")
  (; meta, offsets, sync, auxiliary)
end


function inspectSiemens(io)
    map(raid_entries(seekstart(io))) do entry
        x = siemens_index(io,entry)
        samples=isempty(x.offsets) ? 0 : Int(ltoh(read(seek(io,first(x.offsets)+48),UInt16)))
        (; samples, profiles=length(x.offsets), sync=x.sync, auxiliary=x.auxiliary, pulseq=x.meta.pulseq)
    end
end

function readRawSiemens(io, offsets, shape, ids, dwell;source=nothing)
    samples = if !isnothing(source) && source.reader===:twix
        try
            TwixSignal.decode(source.image,offsets,shape)
        catch
            throw(Rejected(:reader))
        end
    end
    result = Profile[]
    centers = Tuple{Int,Int}[]
    mdh, ch = zeros(UInt8,192), zeros(UInt8,32)
    for (k,pos) in enumerate(offsets)
      read!(seek(io,pos),mdh)
      ns,nc = Int(_u16(mdh,48)),Int(_u16(mdh,50))
      (ns,nc)==shape || throw(Rejected(:channels))
      firstscan = isempty(result)
      data = isnothing(samples) ? Matrix{ComplexF32}(undef,ns,nc) : samples[:,:,k]
      for j in 1:nc
        read!(io,ch)
        _require(_u32(ch,0) >> 8 == 32+8ns,"Invalid channel length")
        id = _u16(ch,24)
        length(ids)<j && push!(ids,id)
        ids[j]==id || throw(Rejected(:channels))
        isnothing(samples) ? read!(io,view(data,:,j)) : skip(io,8ns)
      end
      !firstscan || allunique(ids) || throw(Rejected(:channels))
      _require(all(isfinite,data),"Nonfinite channel samples")
      # Siemens orders line, acquisition, slice, partition before the echo counter.
      c = EncodingCounters(kspace_encode_step_1=_u16(mdh,52), average=_u16(mdh,54),
        slice=_u16(mdh,56), kspace_encode_step_2=_u16(mdh,58), contrast=_u16(mdh,60),
        phase=_u16(mdh,62), repetition=_u16(mdh,64), set=_u16(mdh,66), segment=_u16(mdh,68))
      pre,post = _u16(mdh,80),_u16(mdh,82)
      _require(Int(pre)+post < ns,"Invalid sample cutoffs")
      head = AcquisitionHeader(;slice_fields(mdh)...,idx=c,number_of_samples=ns,active_channels=nc,
        available_channels=nc,scan_counter=_u32(mdh,8),sample_time_us=dwell,
        discard_pre=pre,discard_post=post,center_sample=_u16(mdh,84))
      if _u64(mdh,40) & 0x01000000 != 0
        head.flags |= MRIBase.ACQ_IS_REVERSE
      end
      push!(centers,(_u16(mdh,96),_u16(mdh,98)))
      push!(result,Profile(head,zeros(Float32,0,0),data))
    end
    (; raw=RawAcquisitionData(Dict{String,Any}(),result),centers)
end

function geometry(meta)
    d = meta.fields
    nx = get(d,"sKSpace.lBaseResolution",0)
    ny = get(d,"sKSpace.lPhaseEncodingLines",0)
    nz = get(d,"sKSpace.ucDimension",0)==2 ? 1 : get(d,"sKSpace.lPartitions",1)
    os = get(d,"ReadoutOversamplingFactor",1)
    if meta.pulseq || meta.regrid || get(d,"sKSpace.ucTrajectory",0)!=1 ||
       !all(x->isfinite(x) && isinteger(x) && 1<=x<=65536,(nx,ny,nz,nx*os)) || os<1
        return nothing
    end
    (; encoded=(Int(nx*os),Int(ny),Int(nz)), base=(Int(nx),Int(ny),Int(nz)))
end

function measurement_report(io, number, selection=0;source=nothing)
    evidence = Dict{String,Set{Float64}}()
    index = siemens_index(io,raid_entries(seekstart(io))[number],evidence)
    bind!(source,index.offsets)
    groups,offsets=volume_groups(io,index.offsets,selection)
    meta=index.meta
    isempty(offsets) && throw(Rejected(:empty))
    seek(io,first(offsets)+48)
    ns,nc = Int(ltoh(read(io,UInt16))),Int(ltoh(read(io,UInt16)))
    nc<=256 && 8ns*nc<=16*1024^2 || throw(Rejected(:limits))
    dwell = get(meta.fields,"sRXSPEC.alDwellTime[0]",0.0)/1000
    isfinite(dwell) && 0<=dwell<=1e6 || throw(Rejected(:format))
    grid = geometry(meta)
    ids = UInt16[]
    positions = Set{Tuple{Int,Int}}()
    slices,echoes,reps,lines,partitions,centers,cySet,czSet = (Set{Int}() for _ in 1:8)
    valid = !isnothing(grid)
    repeated = reversed = retained = 0
    pose = nothing
    group = nothing
    grouped = unsupported = cut = moved = false
    reverse_fits=true
    for chunk in Iterators.partition(offsets,min(256,div(16*1024^2,8ns*nc)))
        batch = readRawSiemens(io,chunk,(ns,nc),ids,dwell;source)
        for (p,(cy,cz)) in zip(batch.raw.profiles,batch.centers)
            h = p.head
            i = h.idx
            key = (i.slice,i.contrast,i.repetition,i.average,i.phase,i.set)
            if isnothing(group)
                pose=spatial_pose(h)
                group=key
            elseif !same_pose(pose,spatial_pose(h))
                moved=true
                pose=nothing
            end
            cut |= !iszero(h.discard_pre) || !iszero(h.discard_post)
            grouped |= key!=group
            unsupported |= !all(iszero,(key...,i.segment,i.kspace_encode_step_2,h.discard_pre,h.discard_post))
            push!(slices,i.slice)
            push!(echoes,i.contrast)
            push!(reps,i.repetition)
            push!(lines,i.kspace_encode_step_1)
            push!(partitions,i.kspace_encode_step_2)
            push!(centers,h.center_sample)
            push!(cySet,cy)
            push!(czSet,cz)
            reversed += !iszero(h.flags)
            retained += ns-Int(h.discard_pre)-Int(h.discard_post)
            if !isnothing(grid)
                nx,ny,nz = grid.encoded
                x = nx÷2-Int(h.center_sample)
                y = Int(i.kspace_encode_step_1)+ny÷2-cy
                z = Int(i.kspace_encode_step_2)+nz÷2-cz
                valid &= 0<=y<ny && 0<=z<nz && x+h.discard_pre>=0 &&
                         x+ns-h.discard_post<=nx && h.discard_pre<=h.center_sample<ns-h.discard_post
                if !iszero(h.flags)
                    start=nx÷2-(ns-1-Int(h.discard_post)-Int(h.center_sample))
                    reverse_fits &= start>=0 && start+ns-h.discard_pre-h.discard_post<=nx
                end
                repeated += (y,z) in positions
                push!(positions,(y,z))
            end
        end
    end
    # A 2D protocol can retain an unused 3D partition default. Do not label
    # one observed partition as an incomplete volume without dimensional evidence.
    ambiguous = !isnothing(grid) && grid.encoded[3]>1 && length(partitions)==1 &&
                !haskey(meta.fields,"sKSpace.ucDimension")
    coverage = if !valid || grouped || repeated>0 || ambiguous
        nothing
    else
        (; acquired=length(positions),expected=prod(grid.encoded[2:3]),
            samples=retained,total=prod(grid.encoded),complete=retained==prod(grid.encoded))
    end
    sampling = meta.pulseq ? :pulseq : meta.regrid ? :regrid :
               isnothing(grid) ? :unknown : :cartesian
    unique_value(k)=haskey(evidence,k) && length(evidence[k])==1 && 0<only(evidence[k])<=10000 ? only(evidence[k]) : nothing
    extent=map(unique_value,("readoutfov","phasefov","thickness"))
    base=unique_value("baseresolution")
    detail = (; number, pose, extent, base, sampling, grid, coverage, ambiguous, grouped, unsupported, repeated, reversed,
       channels=length(ids), ids, samples=ns, dwell, profiles=length(offsets),
       signal=8ns*nc*length(offsets), slices=length(slices), echoes=length(echoes), echoIDs=first(sort!(collect(echoes)),64),
       repetitions=length(reps), lines=extrema(lines), partitions=extrema(partitions),
       centers=extrema(centers), lineCenters=extrema(cySet), partitionCenters=extrema(czSet))
    dense(a,c) = extrema(a)==(0,length(a)-1) && c==Set([length(a)÷2]) ? length(a) : nothing
    conversion = conversion_plan(evidence,detail,centers==Set([ns÷2]) && retained==ns*length(offsets),
                                 (dense(lines,cySet),dense(partitions,czSet)))
    dimension=get(meta.fields,"sKSpace.ucDimension",0)
    volume=volume_status(detail,conversion,groups,selection,dimension,cut,moved || !reverse_fits)
    (; detail...,conversion,volume)
end

function inspect(io, requested=0;selection=0,source=nothing)
    Base.ENDIAN_BOM==0x04030201 && 0<filesize(io)<=LIMIT || throw(Rejected(:limits))
    measurements = inspectSiemens(io)
    candidates = findall(m->m.profiles>0,measurements)
    isempty(candidates) && throw(Rejected(:empty))
    number = requested==0 && length(candidates)==1 ? only(candidates) : requested
    number==0 || number in candidates || throw(Rejected(:selection))
    detail = number==0 ? nothing : measurement_report(io,number,selection;source)
    (; measurements,detail)
end
end
