# Session-local policy. Only short, controller-owned commands may change it.
const MIB=1024^2
const WORKER_THREADS=clamp(Sys.CPU_THREADS,1,8)
const MAX_DISPLAY_PLANES=64

mutable struct PlaneCache
    limit::Int
    bytes::Int
    hits::Int
    misses::Int
    epoch::Int
    entries::Vector{Pair{Tuple,String}}
end
PlaneCache()=PlaneCache(16MIB,0,0,0,0,Pair{Tuple,String}[])

function clear_planes!(cache)
    empty!(cache.entries)
    cache.bytes=cache.hits=cache.misses=0
    cache.epoch+=1
end

# Encode outside the server lock. A late render cannot repopulate a cleared cache.
function cached_plane(build,s,run,key)
    cache=s.demo.cache
    epoch,hit=lock(s.lock) do
        (cache.limit==0 || s.stopping || s.demo.id!=run) && return (-1,nothing)
        i=findfirst(p->first(p)==key,cache.entries)
        if isnothing(i)
            cache.misses+=1
            return (cache.epoch,nothing)
        end
        cache.hits+=1
        push!(cache.entries,splice!(cache.entries,i))
        (cache.epoch,last(cache.entries).second)
    end
    isnothing(hit) || return hit
    pixels=build()
    bytes=ncodeunits(pixels)
    lock(s.lock) do
        (s.stopping || s.demo.id!=run || cache.epoch!=epoch || bytes>cache.limit) && return
        any(p->first(p)==key,cache.entries) && return
        while length(cache.entries)>=MAX_DISPLAY_PLANES || cache.bytes+bytes>cache.limit
            cache.bytes-=ncodeunits(popfirst!(cache.entries).second)
        end
        push!(cache.entries,key=>pixels)
        cache.bytes+=bytes
    end
    pixels
end

Base.@kwdef mutable struct ComputePolicy
    revision::Int=0
    mode::String="auto"
    threads::Int=1
    budget::Int=0
    serial::Int=0
    last::Any=nothing
end

prefer_cuda(s)=s.gpu.state==:available && s.compute.mode=="auto"
compute_idle(s)=project_available(s) && !project_busy(s.workspace.project)

function compute_command!(s,message)
    fields=split(message,':')
    p=s.compute
    length(fields) in (3,6) && fields[2]==string(p.revision) || return
    cache=s.demo.cache
    if length(fields)==3
        fields[3]=="clear" || return
    else
        compute_idle(s) && fields[3] in ("auto","cpu") || return
        threads,budget,mb=tryparse.(Int,fields[4:6])
        !isnothing(threads) && threads in 1:WORKER_THREADS && budget in (0,256,512,1024,2048,4096,8192) &&
            mb in (0,4,16,32,64) || return
        p.mode,p.threads,p.budget=String(fields[3]),threads,budget*MIB
        cache.limit=mb*MIB
        if p.mode=="cpu" && !isnothing(s.comparison.device)
            proc=s.comparison.device
            s.comparison.device=nothing
            process_running(proc) && kill(proc)
        end
    end
    clear_planes!(cache)
    p.revision+=1
end

function finish_solver!(s,meter,result,cancelled)
    state=cancelled ? "cancelled" : isnothing(result) ? "failed" : "ready"
    finish_compute!(s,meter,state,isnothing(result) ? "" : result.device;
        peak=isnothing(result) ? 0 : get(result.stats,"peakRSS",0))
end

function compute_snapshot(s)
    p,c=s.compute,s.demo.cache
    (;p.mode,p.threads,p.budget,p.revision,p.serial,p.last,maxThreads=WORKER_THREADS,idle=compute_idle(s),
      free=Int(Sys.free_memory()),cache=(;c.limit,c.bytes,c.hits,c.misses,count=length(c.entries)))
end

# Estimates cover working buffers. The allocator, compiler and driver need
# additional space. A session cap can tighten but never relax a route limit.
function compute_limit(p,free=Sys.free_memory())
    available=max(0,Int(free)-256MIB)
    p.budget==0 ? available : min(p.budget,available)
end

function iterative_bytes(f,input,source)
    samples=isnothing(f) ? 0 : get(f,:samples,0)*get(f,:profiles,0)
    nx,ny,nc=size(input.images)
    raw=source=="mrd" && !isnothing(input.entry) ? input.entry.stamp.size : 0
    nx*ny*(192+64nc)+samples*(32+24nc)+raw+8MIB
end

function begin_compute!(s,kind,estimate)
    lock(s.lock) do
        p=s.compute
        p.serial+=1
        limit=compute_limit(p)
        state=estimate<=limit ? "running" : "budget"
        p.last=(;kind,estimate,limit,state,threads=p.threads,elapsed=0.,peak=0,device="")
        (;serial=p.serial,started=clock(),allowed=state=="running",estimate)
    end
end

function finish_compute!(s,job,state,device="";peak=0)
    lock(s.lock) do
        p=s.compute
        p.serial==job.serial && job.allowed || return
        p.last=(;p.last...,state,device,peak,elapsed=clock()-job.started)
    end
end

function direct_bytes(file,coils,entry)
    if isnothing(file)
        return isnothing(coils) ? 8MIB : 32MIB
    end
    vox=prod(file.dims)*file.depth
    nc=file.channels
    samples=get(file,:profiles,0)*get(file,:samples,0)
    source=isnothing(entry) || get(file,:dat,false) || get(file,:siemens3d,false) ? 0 : entry.stamp.size
    max(get(file,:bytes,0),vox*(48+32nc)+samples*(32+16nc)+source+8MIB)
end

function compute_command(s,worker,args,job;builder=worker_command,preset="")
    cmd=builder===worker_command ? worker_command(worker,args;preset,threads=s.compute.threads) :
        builder(worker,args;preset)
    addenv(cmd,"MRIUI_SIEMENS_READER"=>s.workspace.reader,"OPENBLAS_NUM_THREADS"=>"1","MKL_NUM_THREADS"=>"1","OMP_NUM_THREADS"=>"1",
        "MRIUI_WORK_BYTES"=>string(job.estimate),"MRIUI_WORK_CAP"=>string(s.compute.budget))
end

function device_headroom(cuda)
    required=parse(Int,get(ENV,"MRIUI_WORK_BYTES","0"))
    required==0 || cuda.free_memory()>required || error("Insufficient CUDA memory for this job")
end
