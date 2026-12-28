# Partition and segment are encoding indices within a group.
function volume_groups(io,offsets,selection)
    keys=NTuple{6,Int}[]
    counts=Int[]
    ids=Dict{NTuple{6,Int},Int}()
    selected=Int[]
    buf=zeros(UInt8,14)
    for pos in offsets
        read!(seek(io,pos+54),buf)
        key=map(k->Int(_u16(buf,k)),(2,6,10,0,8,12))
        id=get!(ids,key) do
            length(keys)<1024 || throw(Rejected(:limits))
            push!(keys,key)
            push!(counts,0)
            length(keys)
        end
        counts[id]+=1
        id==selection && push!(selected,pos)
    end
    0<=selection<=length(keys) || throw(Rejected(:selection))
    [(;key,profiles=n) for (key,n) in zip(keys,counts)],selection==0 ? offsets : selected
end

# Optional Pulseq ADC evidence is descriptive. Never infer coordinates or identity from it.
function sequence_evidence(path,d)
    file=path*".$(d.number).seq"
    st=checked_stamp(dirname(path),file)
    isnothing(st) && return :absent
    0<st.size<=16*1024^2 || return :unverified
    try
        open(file) do io
            stamp(stat(io))==st || return :unverified
            bytes=read(io,st.size+1)
            length(bytes)==st.size && stamp(stat(io))==st || return :unverified
            adc=false
            found=false
            for line in eachline(IOBuffer(bytes))
                s=strip(first(split(line,'#';limit=2)))
                isempty(s) && continue
                if startswith(s,"[")
                    adc=s=="[ADC]"
                elseif adc
                    fields=split(s)
                    length(fields)>=4 || return :unverified
                    samples=parse(Int,fields[2])
                    dwell=parse(Float64,fields[3])/1000
                    samples==d.samples && d.dwell>0 && isapprox(dwell,d.dwell;rtol=1e-5) || return :different
                    found=true
                end
            end
            found ? :compatible : :unverified
        end
    catch
        :unverified
    end
end

function volume_status(d,plan,groups,selection,dimension,cut,moved)
    partitions=d.partitions[1]!=d.partitions[2]
    # Pulseq interpreters can advertise a 3D container for a planar ADC train.
    # A singleton encoded partition with no observed kz variation takes the XY path.
    planar=d.sampling==:pulseq && !partitions && plan.grid[3]==1 && !d.unsupported
    candidate=!planar && dimension!=2 && (partitions || dimension in (3,4))
    cart=candidate && partitions && !d.grouped && !moved && !isnothing(d.coverage) &&
        isnothing(plan.block) && Tuple(plan.grid)==d.grid.encoded && all(>(1),plan.grid) &&
        d.channels<=64 && prod(plan.grid)*(d.channels+1)<=170_000_000
    external=candidate && !moved && !d.grouped && !cut && d.dwell>0 && d.reversed==0 &&
        plan.block=="trajectory" && d.profiles<=65536 && d.signal<=128*1024^2
    (;groups,selection,candidate,external,cart,partial=cart && !d.coverage.complete,
        sequence=d.sampling==:pulseq,dimension)
end

function valid_volume_nodes(d,nodes)
    U=parentmodule(@__MODULE__)
    d.volume.external && size(nodes)==(3,d.samples,d.profiles) || throw(Rejected(:geometry))
    grid=Tuple(Int.(d.conversion.grid))
    V=U.Volume3D
    rows=[V.Readout(ordinal=j,readout=j,count=d.samples,offset=1+j*d.samples) for j in 0:d.profiles-1]
    source=d.xyz.source=="nominal" ? :nominal : :measured
    b=V.Block(V.Group(acquisition=0),V.Geometry(grid,d.conversion.fov),d.ids,rows,
        zeros(ComplexF32,d.samples*d.profiles,d.channels),V.Explicit(:other,reshape(nodes,3,:)),
        V.Provenance(source=source,raw_units=:cycles_per_voxel);dwell_us=d.dwell)
    r=U.MRDReader.volume_review(b;limit=64)
    for (kind,a) in ((:radial,r.radial),(:spiral,r.spiral))
        !isnothing(a) && isnothing(a.block) && return (;kind,a.mode,a.bytes)
    end
    throw(Rejected(:coordinates))
end

function bind_volume(bytes,ext,d,opts)
    U=parentmodule(@__MODULE__)
    source,unit,layout,order,nx,ny,fx,fy,fz,key,nz,confirm=opts
    confirm=="confirmed" && source in ("explicit","measured","nominal") && d.volume.external ||
        throw(Rejected(:geometry))
    grid=parse.(Int,(nx,ny,nz))
    fov=parse.(Float64,(fx,fy,fz))
    all(x->0<x<=10000,fov) && isnothing(U.VolumeAdjoint.plan(grid,d.samples*d.profiles,d.channels).block) ||
        throw(Rejected(:capacity))
    nodes=U.MRDReader.volume_nodes(@__MODULE__,bytes,ext,d.samples,d.profiles,grid,fov,d.dwell,
        (unit,layout,order,key),3)
    conversion=(;d.conversion...,grid,fov,block=nothing,missing_fields=String[],inferred=String[])
    review=valid_volume_nodes((;d...,conversion,xyz=(;source)),nodes)
    (;detail=(;d...,conversion,xyz=(;review...,source,order,unit,layout)),nodes)
end
