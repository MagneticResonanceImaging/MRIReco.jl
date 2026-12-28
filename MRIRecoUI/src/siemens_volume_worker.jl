# Shared numerical boundary for a selected Siemens group and its verified MRD.
function siemens_image(raw,d,stage=identity;zerofill=false,prepare=false)
    grid=Tuple(Int.(d.conversion.grid))
    fov=Tuple(Float64.(d.conversion.fov))
    (raw isa Function || length(raw.profiles)==d.profiles) || error("Profile count changed")
    if hasproperty(d,:xyz)
        V=Volume3D
        n=d.samples*d.profiles
        rows=[V.Readout(ordinal=j,readout=j,count=d.samples,offset=1+j*d.samples) for j in 0:d.profiles-1]
        nodes=reduce(hcat,[p.traj for p in raw.profiles])
        data=reduce(vcat,[p.data for p in raw.profiles])
        size(data)==(n,d.channels) || error("Unexpected signal shape")
        b=V.Block(V.Group(acquisition=0),V.Geometry(grid,fov),d.ids,rows,data,
            V.Explicit(:other,nodes),V.Provenance(source=:embedded,raw_units=:cycles_per_voxel);dwell_us=d.dwell)
        return RadialVolume.reconstruct(b,stage;prepare,spiral=d.xyz.kind==:spiral)
    end
    d.volume.cart && (!d.volume.partial || zerofill) || error("Confirm incomplete Cartesian sampling")
    stage("placement")
    k=zeros(ComplexF32,grid...,d.channels)
    mask=prepare && zerofill ? falses(grid) : nothing
    seen=falses(grid[2:3])
    function place(p)
        h=p.head
        y,z=Int(h.idx.kspace_encode_step_1)+1,Int(h.idx.kspace_encode_step_2)+1
        seen[y,z] && error("Repeated line")
        seen[y,z]=true
        lo=Int(h.discard_pre)+1
        hi=d.samples-Int(h.discard_post)
        shift=grid[1]÷2-Int(h.center_sample)
        src=iszero(h.flags & SiemensReader.MRIBase.ACQ_IS_REVERSE) ? (lo:hi) : (hi:-1:lo)
        start=first(src)==lo ? shift+lo : grid[1]÷2+1-(hi-1-Int(h.center_sample))
        isnothing(mask) || (mask[start:start+length(src)-1,y,z].=true)
        @views k[start:start+length(src)-1,y,z,:].=p.data[src,:]
    end
    raw isa Function ? raw(place) : foreach(place,raw.profiles)
    cartesian_image(k,fov,stage;prepare,mask)
end

function siemens_volume(request,stage;prepare=false)
    S=SiemensReader
    path=request["path"]
    verify()=string(checked_stamp(dirname(path),path))==request["signature"] || error("Source changed")
    verify()
    result=open(path) do io
        string(stamp(stat(io)))==request["signature"] || error("Source changed")
        source=S.decoder(path)
        detail=S.inspect(io,request["measurement"];source,selection=request["selection"]).detail
        nodes=nothing
        if !isnothing(request["trajectory"])
            result=S.bound_trajectory(io,path,detail,request["trajectory"])
            detail,nodes=result.detail,result.nodes
            hasproperty(detail,:xyz) || error("Expected XYZ")
        end
        raw=isnothing(nodes) ? (consume->S.siemens_raw(io,detail;consume,source)) : S.siemens_raw(io,detail;nodes,source)
        siemens_image(raw,detail,stage;prepare,zerofill=request["zerofill"])
    end
    verify()
    result
end
