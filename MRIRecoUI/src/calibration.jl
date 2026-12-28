mutable struct CalibrationSession
    revision::Int
    state::Symbol
    result::Union{Nothing,NamedTuple}
    error::Union{Nothing,String}
    process::Union{Nothing,Base.Process}
    task::Union{Nothing,Task}
end
CalibrationSession() = CalibrationSession(0,:idle,nothing,nothing,nothing,nothing)

function reset_calibration!(c)
    c.revision += 1
    c.state = :idle
    c.error = c.result = nothing
    p = c.process
    c.process = nothing
    isnothing(p) || !process_running(p) || kill(p)
end

function calibration_options(s)
    d = s.demo
    d.state==:ready || return
    f = d.file
    if isnothing(f)
        isnothing(d.coils) && return
        nc = d.coils.count
    else
        nc = f.channels
        nc>1 || return
        hasproperty(f,:radial) && return (;block="radial")
        f.depth==1 || return (;block="volume")
    end
    nx,ny = size(d.result.volume)[1:2]
    nc<=24 && min(nx,ny)>=24 && iseven(nx) && iseven(ny) &&
        nx*ny*nc^2<=8_388_608 || return (;block="grid")
    noise = !isnothing(f) && s.mrd.summary["preparation"]["counts"]["noise"]>0
    (;block=nothing,nx,ny,nc,noise)
end

function calibration_job(s,revision,volume,opt,rank,entry,key,cuda,meter)
    c = s.calibration
    result = nothing
    reason = "worker"
    try
        bytes = isnothing(entry) ? UInt8[] : read_source(s.mrd.root,entry)
        worker = joinpath(@__DIR__,"calibration_worker.jl")
        for gpu in (cuda ? (true,false) : (false,))
            args = [gpu ? "cuda" : "cpu",string.((opt.nx,opt.ny,opt.nc,rank,key...))...]
            cmd = compute_command(s,worker,args,meter)
            p = lock(s.lock) do
                (s.stopping || c.revision!=revision) && return nothing
                c.process = open(pipeline(cmd;stderr=devnull),"r+")
            end
            isnothing(p) && return
            try
                write(p,Array(@view volume[:,:,2:opt.nc+1]),Int64(length(bytes)),bytes)
                flush(p)
                stats = JSON.parse(readline(p))
                if haskey(stats,"error")
                    reason = stats["error"]
                    break
                end
                nx,ny = opt.nx,opt.ny
                images = read!(p,Array{ComplexF32}(undef,nx,ny,rank))
                maps = read!(p,similar(images))
                values = read!(p,Matrix{Float32}(undef,nx,ny))
                basis = read!(p,Matrix{ComplexF32}(undef,opt.nc,rank))
                success(p) && all(a->all(isfinite,a),(images,maps,values,basis)) || error("Invalid calibration")
                isnothing(entry) || checked_stamp(s.mrd.root,entry.path)==entry.stamp || error("Changed input")
                device = gpu ? "CUDA GPU" : cuda ? "CPU fallback" : "CPU"
                result = (;stats,device,images,maps,values,basis,peak=maximum(abs,images))
                break
            catch
                gpu || rethrow()
            finally
                close(p)
            end
        end
    catch
        reason = "worker"
    finally
        lock(s.lock) do
            finish_solver!(s,meter,result,c.revision!=revision || s.stopping)
            if !s.stopping && c.revision==revision
                c.process = nothing
                c.result = result
                c.state = isnothing(result) ? :failed : :ready
                c.error = isnothing(result) ? reason : nothing
            end
        end
    end
end

function calibration_request(s,ws,message)
    c,d = s.calibration,s.demo
    opt = calibration_options(s)
    tile = nothing
    r = c.result
    parts = split(message,':')
    if !s.stopping && !isnothing(opt) && isnothing(opt.block) && length(parts)>=3 &&
       parts[2]==string(d.id) && parts[3]==string(c.revision)
        if parts[1]=="calview" && length(parts)==6 && !isnothing(r)
            i = tryparse(Int,parts[4])
            if !isnothing(i) && 1<=i<=size(r.maps,3) && parts[5] in ("map","image","value") &&
               parts[6] in ("phase","magnitude") && !(parts[5]=="value" && parts[6]=="phase")
                tile = (;r,i,kind=String(parts[5]),mode=String(parts[6]))
            end
        elseif ws===s.controller && parts[1]=="calclear"
            reset_sense!(s.sense)
            reset_calibration!(c)
        elseif ws===s.controller && parts[1]=="espirit" && length(parts)==5 &&
               c.state!=:running && parts[5] in ("0","1")
            rank = tryparse(Int,parts[4])
            white = parts[5]=="1"
            if !isnothing(rank) && 2<=rank<=opt.nc && (!white || opt.noise)
                entry = white ? only(filter(e->e.id==s.mrd.selected,s.mrd.entries)) : nothing
                key = white ? d.file.key : ()
                estimate=opt.nx*opt.ny*(64opt.nc+24opt.nc^2)+8MIB+(white ? entry.stamp.size : 0)
                meter=begin_compute!(s,"Calibration",estimate)
                if meter.allowed
                    reset_sense!(s.sense)
                    reset_calibration!(c)
                    c.state = :running
                    rev,volume = c.revision,d.result.volume
                    c.task = @async calibration_job(s,rev,volume,opt,rank,entry,key,prefer_cuda(s),meter)
                end
            end
        end
    end
    summary = isnothing(c.result) ? nothing : (;c.result.stats,c.result.device)
    (;opt,c.revision,c.state,c.error,summary),tile
end

function calibration_tile(t)
    isnothing(t) && return
    volume = t.kind=="map" ? t.r.maps : t.kind=="image" ? t.r.images :
             reshape(ComplexF32.(t.r.values),size(t.r.values)...,1)
    index = t.kind=="value" ? 1 : t.i
    peak = t.kind=="image" ? t.r.peak : 1f0
    pixels = display_plane(ViewerResult(volume,peak,"",""),(index,t.mode))
    (;t.i,t.kind,t.mode,pixels)
end
