# Loaded in the isolated scientific worker. Keep both sources in ADC order.
function radial_direct(signal,nodes,t,dims,fov,stage=identity)
    size(nodes)==(2,t.ns,t.np) && size(signal,1)==t.count || error("Invalid radial layout")
    check = MRDReader.sampling_report(nodes,t.dwell,t.source;normalized=t.normalized)
    gate = MRDReader.radial_report(check,(dims...,1),size(signal,2);spiral=get(t,:spiral,false))
    isnothing(t.radialBlock) && isnothing(gate.radialBlock) || error("Unsupported radial series")
    all(isfinite,signal) && any(!iszero,signal) || error("Invalid radial signal")
    acq = Phantom.RecoContract.radial(signal,nodes,t,dims,fov)
    stage("density")
    gpu = Phantom.accelerator[]
    isnothing(gpu) || return Array(Phantom.RecoContract.gpu_direct(acq,gpu,stage))
    image = Phantom.RecoContract.native_direct(acq;checked_density=true,stage)
    nc = size(signal,2)
    size(image)==(dims...,1,1,nc,1) && all(isfinite,image) && maximum(abs,image)>0 ||
        error("Invalid radial image")
    ChannelImages.pack(image,stage)
end

function radial_mrd(bytes,stage=identity; samples=false)
    stage("coordinates")
    function assemble(rows,s,plans)
        t = s.trajectory
        !isnothing(t) && hasproperty(t,:radialBlock) && isnothing(t.radialBlock) ||
            error("Missing or unsupported trajectory")
        nc = first(s.channels)
        nodes = Array{Float32}(undef,2,t.ns,t.np)
        signal = Matrix{ComplexF32}(undef,t.count,nc)
        for (p,row) in enumerate(rows)
            nodes[:,:,p] = reshape(row.traj,2,t.ns)
            signal[(p-1)*t.ns+1:p*t.ns,:] = reshape(reinterpret(ComplexF32,vec(row.data)),t.ns,nc)
        end
        (; signal,nodes,t,dims=Tuple(s.grid[1:2]),fov=s.fov)
    end
    a = MRDReader.inspect(bytes;consume=assemble)
    samples && return a
    radial_direct(a.signal,a.nodes,a.t,a.dims,a.fov,stage)
end

function radial_dat(request,stage=identity; samples=false)
    R = SiemensReader
    stage("coordinates")
    path = request["path"]
    check(st) = string(st)==request["signature"] || error("Changed acquisition")
    check(checked_stamp(dirname(path),path))
    a = open(path,"r") do io
        check(stamp(stat(io)))
        source=R.decoder(path)
        d = R.inspect(io,request["measurement"];source).detail
        bound = R.bound_trajectory(io,path,d,request["trajectory"])
        t = bound.detail.trajectory
        isnothing(t.radialBlock) || error("Blocked trajectory")
        index = R.siemens_index(io,R.raid_entries(seekstart(io))[d.number])
        signal = Matrix{ComplexF32}(undef,t.count,d.channels)
        offset = 0
        for chunk in Iterators.partition(index.offsets,min(256,div(16*1024^2,8*d.samples*d.channels)))
            batch = R.readRawSiemens(io,chunk,(d.samples,d.channels),d.ids,d.dwell;source)
            for p in batch.raw.profiles
                signal[offset+1:offset+d.samples,:] = p.data
                offset += d.samples
            end
        end
        offset==t.count || error("Incomplete series")
        check(stamp(stat(io)))
        plan = bound.detail.conversion
        (; signal,pose=d.pose,ids=d.ids,nodes=bound.nodes,adc=get(bound,:adc,nothing),t,dims=plan.grid[1:2],fov=plan.fov)
    end
    samples && return a
    radial_direct(a.signal,a.nodes,a.t,a.dims,a.fov,stage)
end
