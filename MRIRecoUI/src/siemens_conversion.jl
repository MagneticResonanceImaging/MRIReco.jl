# Cartesian adapter of the fork's MRIFiles Siemens converter (698402e6).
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
    values = get!(evidence,name,Set{Float64}())
    length(values)<2 && push!(values,v)
  end
end


# Show only technical, allowlisted evidence. Never infer a scanner frequency.
function conversion_plan(e, detail, centered, dense)
    conflicts = sort!([k for (k,v) in e if length(v)>1])
    val(k,default=nothing) = haskey(e,k) && length(e[k])==1 ? only(e[k]) : default
    inferred = String[]
    missing_fields = String[]
    freq = val("h1resonancefrequency_hz")
    valid_hz(freq) || (freq=nothing)
    planar = val("dimension")==2
    base = val("baseresolution")
    os = val("readoutoversamplingfactor")
    if isnothing(os) && centered && !isnothing(base) && base>0 && detail.samples/base in (1,2)
        os = detail.samples/base
        push!(inferred,"readout factor")
    end
    function axis(key,i)
        n = val(key)
        if isnothing(n) && !isnothing(dense[i])
            push!(inferred,key)
            return dense[i]
        end
        n
    end
    mul(a,b) = isnothing(a) || isnothing(b) ? nothing : a*b
    dims = (mul(base,os),axis("phaseencodinglines",1),planar ? 1 : axis("partitions",2))
    fov = (mul(val("readoutfov"),os),val("phasefov"),
           mul(val("thickness"),planar ? 1 : 1+val("sliceoversamplingfordialog",0)))
    for (x,label) in zip(dims,("encoded width","phase lines","partitions"))
        !isnothing(x) && isinteger(x) && 1<=x<=65535 || push!(missing_fields,label)
    end
    for (x,label) in zip(fov,("readout FOV","phase FOV","slab FOV"))
        !isnothing(x) && isfinite(x) && 0<x<=1e6 || push!(missing_fields,label)
    end
    # A verified sidecar replaces Cartesian grid/FOV assumptions only.
    noncart = detail.sampling in (:pulseq,:regrid) || val("trajectory")!=1 || val("alregridmode",0)>1
    block = if any(k->!noncart || !(k in ("baseresolution","phaseencodinglines","readoutoversamplingfactor",
                                           "readoutfov","phasefov","thickness")),conflicts)
        "conflict"
    elseif haskey(e,"h1resonancefrequency_hz") && isnothing(freq)
        "frequency"
    elseif noncart
        "trajectory"
    elseif detail.grouped || detail.repeated>0
        "series"
    elseif detail.ambiguous || (isnothing(val("dimension")) && detail.partitions[1]==detail.partitions[2] && something(dims[3],1)>1)
        "dimension"
    elseif !isempty(missing_fields) || os<1
        "geometry"
    elseif detail.signal>1024^3 || detail.profiles>65536
        "capacity"
    else
        nothing
    end
    (; block,frequency=isnothing(freq) ? nothing : Int(freq),missing_fields,conflicts,inferred,
       grid=map(x->!isnothing(x) && isfinite(x) ? x : nothing,dims),
       fov=map(x->!isnothing(x) && isfinite(x) ? x : nothing,fov))
end

valid_hz(n) = n isa Real && isinteger(n) && 0<n<=typemax(UInt32)

function _verify_mrd(raw,file)
  check = RawAcquisitionData(file)
  for key in ("encodedSize","encodedFOV","reconSize","reconFOV","receiverChannels","H1resonanceFrequency_Hz")
    _require(raw.params[key]==check.params[key],"MRD header mismatch for $key")
  end
  expected = raw.params["trajectory"]
  _require(check.params["trajectory"]==expected && length(check.profiles)==length(raw.profiles),
           "MRD acquisition layout mismatch")
  for (a,b) in zip(raw.profiles,check.profiles)
    ha,hb = IOBuffer(),IOBuffer()
    write(ha,a.head)
    write(hb,b.head)
    _require(take!(ha)==take!(hb) && isequal(a.data,b.data) && isequal(a.traj,b.traj),
             "MRD profile mismatch")
  end

  nothing
end


# Write only to a fresh private staging directory. The session publishes after
# checking the source stamp and request revision again.
function convertSiemensToMRD(io, detail, path, supplied=nothing; nodes=nothing,source=nothing)
    raw=siemens_raw(io,detail,supplied;nodes,path,source)
    file=MRIFiles.ISMRMRDFile(path)
    MRIFiles.save(file,raw)
    _verify_mrd(raw,file)
    (;frequency=Int(raw.params["H1resonanceFrequency_Hz"]),source=isnothing(supplied) ? "protocol" : "supplied",bytes=filesize(path))
end

function siemens_raw(io,detail,supplied=nothing;nodes=nothing,path=nothing,consume=nothing,source=nothing)
    xyz=hasproperty(detail,:xyz)
    custom = hasproperty(detail,:trajectory) || xyz
    custom == !isnothing(nodes) || throw(Rejected(:coordinates))
    if xyz
        size(nodes)==(3,detail.samples,detail.profiles) || throw(Rejected(:nodecount))
        valid_volume_nodes(detail,nodes)
    elseif custom
        size(nodes)==(2,detail.samples,detail.profiles) || throw(Rejected(:nodecount))
        sampling_report(nodes,detail.dwell,detail.trajectory.source)
    end
    plan = detail.conversion
    isnothing(plan.block) || throw(Rejected(:blocked))
    isnothing(plan.frequency) || isnothing(supplied) || throw(Rejected(:frequency))
    freq = isnothing(plan.frequency) ? supplied : plan.frequency
    isnothing(path) || valid_hz(freq) || throw(Rejected(:frequency))
    isnothing(path) || !ispath(path) && !islink(path) || throw(Rejected(:exists))
    index = siemens_index(io,raid_entries(seekstart(io))[detail.number])
    dims = Tuple(Int.(plan.grid))
    _,offsets=volume_groups(io,index.offsets,detail.volume.selection)
    # Bound decoder scratch while retaining the profiles required by MRIBase.
    bytes=8*detail.samples*detail.channels
    0<bytes<=16*1024^2 && (isnothing(consume) ? length(offsets) : min(length(offsets),256))*(bytes+1024)<max(0,Int(Sys.free_memory())-256*1024^2) ||
        throw(Rejected(:limits))
    profiles=Profile[]
    isnothing(consume) && sizehint!(profiles,length(offsets))
    j=0
    ids=copy(detail.ids)
    # A mask represents ascending hardware IDs only. Never reorder the signal columns.
    mask=zeros(UInt64,16)
    if detail.volume.candidate && issorted(detail.ids) && all(<(1024),detail.ids)
        for id in detail.ids
            mask[Int(id)÷64+1] |= UInt64(1)<<(Int(id)%64)
        end
    end
    seen = Set{Tuple{Int,Int}}()
    for chunk in Iterators.partition(offsets,min(256,div(16*1024^2,bytes)))
      batch=readRawSiemens(io,chunk,(detail.samples,detail.channels),ids,detail.dwell;source)
      for (p,(cy,cz)) in zip(batch.raw.profiles,batch.centers)
        j+=1
        isnothing(consume) && push!(profiles,p)
        h = p.head
        h.version = 1
        h.channel_mask=Tuple(mask)
        c = h.idx
        if custom
            p.traj = nodes[:,:,j]
            h.trajectory_dimensions = xyz ? 3 : 2
            xyz && (c.kspace_encode_step_2=0)
            c.kspace_encode_step_1 = j-1
            continue
        end
        y = Int(c.kspace_encode_step_1)+dims[2]÷2-cy
        z = Int(c.kspace_encode_step_2)+dims[3]÷2-cz
        start = dims[1]÷2-Int(h.center_sample)
        0<=y<dims[2] && 0<=z<dims[3] && start+h.discard_pre>=0 &&
            start+detail.samples-h.discard_post<=dims[1] &&
            h.discard_pre<=h.center_sample<detail.samples-h.discard_post || throw(Rejected(:geometry))
        (y,z) in seen && throw(Rejected(:series))
        push!(seen,(y,z))
        c.kspace_encode_step_1 = y
        c.kspace_encode_step_2 = z
        isnothing(consume) || consume(p)
    end
    end
    j==detail.profiles || throw(Rejected(:series))
    isnothing(consume) || return nothing
    isnothing(path) && return RawAcquisitionData(Dict{String,Any}(),profiles)
    params = MRIBase.minimalHeader(dims,Tuple(Float64.(plan.fov));
        tr_name="cartesian",numChannels=detail.channels,f_res=Int(freq))
    params["reconSize"] = copy(params["encodedSize"])
    params["reconFOV"] = copy(params["encodedFOV"])
    if custom
        params["trajectory"] = "other"
        params["trajectoryDescription"] = Dict{String,Any}("identifier"=>(xyz ? "MRIRecoUI.xyz.3d" : "MRIBase.custom.2d"))
        params["enc_lim_kspace_encoding_step_1"] = MRIBase.Limit(0,detail.profiles-1,0)
    else
        for i in 1:2
            n = dims[i+1]
            params["enc_lim_kspace_encoding_step_$i"] = MRIBase.Limit(0,n-1,n÷2)
        end
    end
    RawAcquisitionData(params,profiles)
end
