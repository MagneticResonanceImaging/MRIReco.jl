const COIL_GRID = (128,128,8)
mutable struct Demo
    cache::PlaneCache
    lab::Union{Nothing,NamedTuple}
    coils::Union{Nothing,NamedTuple}
    file::Union{Nothing,NamedTuple}
    id::Int
    state::Symbol
    events::Vector{String}
    result::Union{Nothing,ViewerResult}
    process::Union{Nothing,Base.Process}
    task::Union{Nothing,Task}
end
Demo() = Demo(PlaneCache(), nothing, nothing, nothing, 0, :idle, String[], nothing, nothing, nothing)

const STAGES = ("cuda", "fallback", "coordinates", "density", "adjoint", "loading", "array", "combine", "maps", "validate", "placement", "phantom", "sampling", "direct", "display")

# Called under the server lock. The run ID invalidates late events and results.
function invalidate!(d)
    clear_planes!(d.cache)
    d.id += 1
    d.lab = nothing
    d.coils = nothing
    d.file = nothing
    d.state = :idle
    empty!(d.events)
    d.result = nothing
    isnothing(d.process) || kill(d.process)
end

function publish!(s, id, state, result=nothing)
    lock(s.lock) do
        d = s.demo
        (s.stopping || d.id != id || d.state != :running) && return false
        d.state = state
        d.result = result
        state==:ready && queue_output!(s,result)
        true
    end
end

function volume_arguments(file)
    if get(file,:siemens3d,false)
        return ["siemens3d"]
    elseif !isnothing(file) && get(file,:spiral3d,false)
        return file.example ? ["g3s",file.mode,string(file.arms),string(file.channels),string(file.noise),string(file.seed)] :
            ["spiral3d",string(file.group),file.unit,file.family]
    elseif !isnothing(file) && get(file,:radial3d,false)
        return file.example ? ["g3r",file.mode,string(file.profiles),string(file.channels)] :
            ["radial3d",string(file.group),file.unit]
    end
    ["file",string.(file.key)...,string.(file.dims)...,string(file.depth),string(file.channels)]
end

function compute_demo(s, id, file=nothing, entry=nothing, coils=nothing; signature=nothing, retry=false,lab=nothing,command_builder=worker_command,job=nothing)
    if isnothing(job)
        job=lock(s.lock) do
            (s.stopping || s.demo.id!=id) && return nothing
            clear_planes!(s.demo.cache)
            begin_compute!(s,"Direct",direct_bytes(file,coils,entry))
        end
        isnothing(job) && return
        if !job.allowed
            publish!(s,id,:failed)
            return
        end
    end
    peak=0
    worker = joinpath(@__DIR__, "demo_worker.jl")
    radial = !isnothing(file) && hasproperty(file,:radial)
    dat3=!isnothing(file) && get(file,:siemens3d,false)
    native = dat3 || (radial && file.dat)
    if !isnothing(file) && !radial && file.depth>1
        args=volume_arguments(file)
    else
        args = radial ? [native ? "radial-dat" : "radial-mrd"] : !isnothing(coils) ? ["coils"] : isnothing(file) ? ["stack"] : ["file",string.(file.key)...,string.(file.dims)...,string(file.depth),string(file.channels)]
    end
    isnothing(lab) || (args=["lab",string.(values(lab))...])
    if !retry && s.compute.mode=="auto" && s.gpu.state == :checking
        wait(s.gpu.task)
    end
    cuda = !retry && prefer_cuda(s)
    cuda && pushfirst!(args,"--cuda")
    try
        plan_job = !cuda && !dat3 && !radial && first(args) ∉ ("g3r","radial3d","g3s","spiral3d") && engine_identity().api
        cmd = compute_command(s,worker,args,job;builder=command_builder,preset=plan_job ? "direct" : "")
        if !isnothing(coils) && coils.imported
            path = joinpath(s.mrd.root,"practice.coil.h5")
            signature = checked_stamp(s.mrd.root,path)
            !isnothing(signature) && signature.size <= 4*1024^2 || error("Missing or oversized calibration")
            entry = MRDEntry("calibration",path,signature)
        end
        companion = native ? entry.path * ".$(file.measurement).trajectory.csv" : nothing
        bytes = if dat3
            checked_stamp(s.dat.root,entry.path)==entry.stamp || error("Changed input")
            codeunits(JSON.json((;entry.path,signature=string(entry.stamp),file.measurement,file.selection,
                file.zerofill,trajectory=isnothing(signature) ? nothing : trajectory_payload(signature))))
        elseif native
            checked_stamp(s.dat.root,entry.path)==entry.stamp &&
                unchanged_trajectory(companion,signature) || error("Changed Siemens input")
            codeunits(JSON.json((; entry.path,signature=string(entry.stamp),
                                    file.measurement,trajectory=trajectory_payload(signature))))
        else
            isnothing(entry) ? UInt8[] : read_source(s.mrd.root,entry)
        end
        proc = lock(s.lock) do
            (s.stopping || s.demo.id != id) && return nothing
            s.demo.process = isnothing(file) && isnothing(coils) ? open(pipeline(cmd;stderr=devnull), "r") : open(pipeline(cmd; stderr=devnull),"r+")
        end
        isnothing(proc) && return
        result = nothing
        versions = ""
        try
            if !isnothing(file) || !isnothing(coils)
                write(proc,Int64(length(bytes)))
                write(proc,bytes)
                flush(proc)
            end
            for line in eachline(proc)
                startswith(line, "MRIUI ") || continue
                value = String(chopprefix(line, "MRIUI "))
                if value in STAGES
                    lock(s.lock) do
                        d = s.demo
                        d.id == id && !s.stopping && push!(d.events, value)
                    end
                elseif startswith(value,"peak ")
                    peak=parse(Int,value[6:end])
                elseif startswith(value, "versions ")
                    _, mri, fft = split(value)
                    versions = "MRIReco $(VersionNumber(mri)) · FFTW $(VersionNumber(fft))"
                elseif value == "volume" && !isempty(versions)
                    shape = !isnothing(coils) ? (COIL_GRID[1],COIL_GRID[2],1+3*coils.count) : isnothing(file) ? PHANTOM_SHAPE :
                            (file.dims...,file.depth*(file.channels==1 ? 1 : 1+file.channels))
                    volume = read!(proc, Array{ComplexF32}(undef, shape))
                    result = !isnothing(coils) ? ViewerResult(volume, maximum(abs,@view(volume[:,:,1])), versions, "") :
                             isnothing(file) ? ViewerResult(volume, versions;lab) :
                             ViewerResult(volume, maximum(abs,volume), versions, "")
                end
            end
            success(proc) && !isnothing(result) || error("Missing reconstructed stack")
            isnothing(entry) || checked_stamp(native ? s.dat.root : s.mrd.root,entry.path) == entry.stamp ||
                error("Changed source")
            !native || (dat3 && isnothing(signature)) || unchanged_trajectory(companion,signature) || error("Changed trajectory")
            publish!(s, id, :ready, result) && finish_compute!(s,job,"ready",cuda ? "CUDA GPU" : retry ? "CPU fallback" : "CPU";peak)
        finally
            close(proc)
        end
    catch
        if cuda
            # Retry in a clean process even if the device context was lost.
            valid = lock(s.lock) do
                d = s.demo
                (s.stopping || d.id != id || d.state != :running) && return false
                push!(d.events,"fallback")
                true
            end
            valid && compute_demo(s,id,file,entry,coils;signature,retry=true,lab,command_builder,job)
        elseif publish!(s, id, :failed) && isnothing(file) && isnothing(coils)
            @warn "Synthetic reconstruction failed"
        end
    finally
        lock(s.lock) do
            if s.demo.id==id
                s.demo.process=nothing
                s.demo.state==:failed && finish_compute!(s,job,"failed")
            else
                finish_compute!(s,job,"cancelled")
            end
        end
    end
end

function demo_command!(s, message)
    d = s.demo
    if d.state==:idle && startswith(message,"demo:$(d.id):g3s:")
        parts=split(message,':')
        length(parts)==8 && parts[4] in ("stack","cones") && parts[5] in ("4","16") &&
            parts[6] in ("1","4") && parts[7] in ("0","5","15") && occursin(r"^[0-9]{1,6}$",parts[8]) || return
        arms,nc,noise,seed=parse.(Int,parts[5:8])
        profiles=64arms
        plan=VolumeAdjoint.plan(Radial3D.GRID,Spiral3D.NS*profiles,nc)
        isnothing(plan.block) || return
        file=(;spiral3d=true,example=true,dims=(64,64),depth=64,fov=Radial3D.FOV,
               dwell=2.,mode=String(parts[4]),profiles,arms,noise,seed,samples=Spiral3D.NS,channels=nc,bytes=plan.bytes)
        start_volume!(s,file,nothing)
    elseif d.state==:idle && startswith(message,"demo:$(d.id):g3r:")
        parts=split(message,':')
        length(parts)==6 && parts[4] in ("full","out") && parts[5] in ("1024","4096") &&
            parts[6] in ("1","4") || return
        nc=parse(Int,parts[6])
        count=parse(Int,parts[5])
        plan=Radial3D.plan(Radial3D.GRID,64count,nc)
        isnothing(plan.block) || return
        file=(;radial3d=true,example=true,dims=(64,64),depth=64,fov=Radial3D.FOV,
               dwell=2.,mode=String(parts[4]),profiles=count,samples=64,channels=nc,bytes=plan.bytes)
        start_volume!(s,file,nothing)
    elseif d.state == :idle && message in ("coils:$(d.id)", "calibration:$(d.id)")
        imported = startswith(message,"calibration:")
        imported && (isnothing(s.mrd.root) || s.mrd.scoped) && return
        coils = (; count=COIL_GRID[3], imported)
        d.coils = coils
        d.id += 1
        d.state = :running
        d.events = ["loading"]
        id = d.id
        d.task = @async compute_demo(s,id,nothing,nothing,coils)
    elseif (message == "demo:$(d.id)" || startswith(message,"demo:$(d.id):")) && d.state != :running && isnothing(d.file) && isnothing(d.coils)
        lab=try
            message=="demo:$(d.id)" ? nothing : lab_options(split(message,':')[3:end])
        catch
            return
        end
        d.lab=lab
        d.id += 1
        d.state = :running
        d.events = ["loading"]
        d.result = nothing
        id = d.id
        d.task = @async compute_demo(s, id;lab)
    elseif message == "dismiss:$(d.id)" && d.state != :idle
        isnothing(d.file) || (volume_job(d.file) && d.file.example) || stop_mrd!(hasproperty(d.file,:dat) && d.file.dat ? s.dat : s.mrd)
        reset_sense!(s.sense)
        reset_calibration!(s.calibration)
        invalidate!(d)
        d.process = nothing
    end
end
