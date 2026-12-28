include("SiemensRaw.jl")

export SiemensFile, inspectSiemens, readRawSiemens, siemensRadialNodes

"""Siemens VD/VE RAID file. Measurement indices are one-based."""
struct SiemensFile <: MRIFile
  filename::String
end

# Byte offsets below are zero-based, including unaligned fields.
_u16(b, i) = UInt16(b[i+1]) | UInt16(b[i+2]) << 8
_u32(b, i) = UInt32(_u16(b,i)) | UInt32(_u16(b,i+2)) << 16
_u64(b, i) = UInt64(_u32(b,i)) | UInt64(_u32(b,i+4)) << 32
_require(ok, msg) = ok || throw(ArgumentError(msg))

function raid_entries(io)
  nbytes = filesize(io)
  _require(nbytes >= 8 && ltoh(read(io, UInt32)) == 0, "Expected VD/VE RAID header")
  n = Int(ltoh(read(io, UInt32)))
  _require(1 <= n <= 64 && 8+152n <= nbytes, "Invalid RAID table")
  map(1:n) do j
    seek(io, 16+152*(j-1))
    offset, len = ltoh(read(io, UInt64)), ltoh(read(io, UInt64))
    _require(8+152n <= offset <= nbytes && 4 <= len <= nbytes-offset, "Invalid measurement range")
    (start=Int(offset), stop=Int(offset+len))
  end
end

function siemens_header(io, entry, discover=nothing)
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
  isnothing(discover) || discover(text)
  fields = Dict{String,Float64}()
  for m in eachmatch(r"(?m)^[ \t]*(sKSpace\.\w+|sSliceArray\.asSlice\[0\]\.\w+|sRXSPEC\.alDwellTime\[0\]|ReadoutOversamplingFactor)\s*=\s*(0x[0-9a-fA-F]+|[-+0-9.eE]+)",text)
    key, value = m.captures
    v = startswith(value,"0x") ? tryparse(Int,value) : tryparse(Float64,value)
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

function siemens_index(io, entry, discover=nothing)
  meta = siemens_header(io,entry,discover)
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

"""List measurement counts and Pulseq hints without returning identifiers or sample payloads."""
function inspectSiemens(f::SiemensFile)
  open(f.filename) do io
    map(raid_entries(io)) do entry
      x = siemens_index(io,entry)
      (profiles=length(x.offsets), sync=x.sync, auxiliary=x.auxiliary, pulseq=x.meta.pulseq)
    end
  end
end

function selected_index(io, measurement, discover=nothing)
  entries = raid_entries(io)
  if !isnothing(measurement)
    _require(measurement isa Integer && 1 <= measurement <= length(entries),"Invalid measurement")
    return siemens_index(io,entries[measurement],discover)
  end
  candidates = filter(pair -> !isempty(last(pair).offsets), [(e,siemens_index(io,e)) for e in entries])
  _require(length(candidates)==1,"Specify measurement explicitly when image selection is ambiguous")
  entry,selected = only(candidates)
  if !isnothing(discover)
    siemens_header(io,entry,discover)
  end
  selected
end

"""Read image profiles in acquisition order without inferring geometry. Optional `profiles` selects
one-based image indices. MRITwixTools reads bounded blocks by default. Set `reader=:native` for the compatibility reader. Returns profiles, channel IDs and raw line/partition centers."""
function readRawSiemens(f::SiemensFile; measurement=nothing, profiles=nothing, reader=:twix)
  _read_siemens(f,measurement,profiles,nothing,reader)
end

include("TwixSignal.jl")

function _read_siemens(f,measurement,profiles,discover,reader=:twix)
  reader in (:native,:twix) || throw(ArgumentError("Choose :native or :twix"))
  open(f.filename) do io
    _require(Base.ENDIAN_BOM == 0x04030201,"Expected little-endian system")
    index = selected_index(io,measurement,discover)
    offsets = isnothing(profiles) ? index.offsets : index.offsets[collect(profiles)]
    _require(!isempty(offsets),"No image profiles")
    image = reader===:twix ? TwixSignal.select_image(f.filename,index.offsets) : nothing
    header = read!(seek(io,first(offsets)),zeros(UInt8,192))
    shape = (Int(_u16(header,48)),Int(_u16(header,50)))
    blocksize = clamp(div(16*1024^2,8prod(shape)),1,256)
    dwell = get(index.meta.fields,"sRXSPEC.alDwellTime[0]",0.0)/1000
    result = Profile[]
    ids = UInt16[]
    centers = Tuple{Int,Int}[]
    mdh, ch = zeros(UInt8,192), zeros(UInt8,32)
    for block in Iterators.partition(offsets,blocksize)
      samples = isnothing(image) ? nothing : TwixSignal.decode(image,block,shape)
      for (k,pos) in enumerate(block)
        read!(seek(io,pos),mdh)
        ns,nc = Int(_u16(mdh,48)),Int(_u16(mdh,50))
        firstscan = isempty(result)
        _require(firstscan || size(result[1].data)==(ns,nc),"Changing scan dimensions")
        data = isnothing(samples) ? Matrix{ComplexF32}(undef,ns,nc) : samples[:,:,k]
        _require(size(data)==(ns,nc),"Twix samples disagree with acquisition dimensions")
        for j in 1:nc
          read!(io,ch)
          _require(_u32(ch,0) >> 8 == 32+8ns,"Invalid channel length")
          id = _u16(ch,24)
          firstscan && push!(ids,id)
          _require(ids[j]==id,"Channel order changed")
          isnothing(samples) ? read!(io,view(data,:,j)) : skip(io,8ns)
        end
        _require(!firstscan || allunique(ids),"Duplicate channel ID")
        _require(all(isfinite,data),"Nonfinite channel samples")
        # Siemens orders line, acquisition, slice, partition before the echo counter.
        c = EncodingCounters(kspace_encode_step_1=_u16(mdh,52), average=_u16(mdh,54),
          slice=_u16(mdh,56), kspace_encode_step_2=_u16(mdh,58), contrast=_u16(mdh,60),
          phase=_u16(mdh,62), repetition=_u16(mdh,64), set=_u16(mdh,66), segment=_u16(mdh,68))
        pre,post = _u16(mdh,80),_u16(mdh,82)
        _require(Int(pre)+post < ns,"Invalid sample cutoffs")
        head = AcquisitionHeader(idx=c,number_of_samples=ns,active_channels=nc,
          available_channels=nc,scan_counter=_u32(mdh,8),sample_time_us=dwell,
          discard_pre=pre,discard_post=post,center_sample=_u16(mdh,84))
        if _u64(mdh,40) & 0x01000000 != 0
          head.flags |= MRIBase.ACQ_IS_REVERSE
        end
        push!(centers,(_u16(mdh,96),_u16(mdh,98)))
        push!(result,Profile(head,zeros(Float32,0,0),data))
      end
    end
    (profiles=result,channel_ids=ids,centers=centers,metadata=index.meta)
  end
end
readRawSiemens(path::AbstractString; kwargs...) = readRawSiemens(SiemensFile(path);kwargs...)

include("Geometry.jl")

include("Conversion.jl")
