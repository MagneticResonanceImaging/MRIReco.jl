mutable struct SenseSession
    revision::Int
    state::Symbol
    step::Int
    result::Union{Nothing,NamedTuple}
    settings::Union{Nothing,NamedTuple}
    process::Union{Nothing,Base.Process}
    task::Union{Nothing,Task}
end
SenseSession() = SenseSession(0,:idle,0,nothing,nothing,nothing,nothing)

function reset_sense!(c)
    c.revision += 1
    c.state = :idle
    c.step = 0
    c.result = c.settings = nothing
    p = c.process
    c.process = nothing
    isnothing(p) || !process_running(p) || kill(p)
end

include("volume_sense.jl")

function sense_options(s)
    d = s.demo
    d.state==:ready || return
    f = d.file
    practice = isnothing(f)
    practice && isnothing(d.coils) && return
    nc = practice ? d.coils.count : f.channels
    nc>=2 || return
    nx,ny = size(d.result.volume)[1:2]
    !practice && f.depth!=1 && return volume_options(s,f)
    nx*ny*nc<=4_194_304 || return (;block="budget")
    radial = !practice && hasproperty(f,:radial)
    source = radial ? (f.dat ? "dat" : "mrd") : "cartesian"
    choices = String[]
    !radial && s.calibration.state==:ready && push!(choices,"espirit")
    if practice
        push!(choices,"estimated")
        push!(choices,d.coils.imported ? "imported" : "reference")
    end
    push!(choices,"smooth")
    dwell = practice ? 10.0 : get(f,:dwell,0.0)
    (;block=nothing,nx,ny,nc,source,choices,dwell,practice,samples=radial ? f.samples : nx)
end

# The direct result and its checked source stay fixed for the entire job.
function sense_input(s,opt,method)
    d = s.demo
    base = capture_pin(s,1,"magnitude",false)
    isnothing(base) && return
    if method=="espirit"
        c = s.calibration.result
        return (;base,c.images,c.maps,white=c.stats["whitened"],entry=nothing,stamp=nothing)
    end
    nc = opt.nc
    images = @view d.result.volume[:,:,2:1+nc]
    maps = if method ∉ ("smooth","raw")
        start = method=="estimated" ? nc+2 : 2nc+2
        @view d.result.volume[:,:,start:start+nc-1]
    end
    m = opt.source=="dat" ? s.dat : s.mrd
    entry = opt.source=="cartesian" ? nothing : only(filter(e->e.id==m.selected,m.entries))
    (;base,images,maps,white=false,entry,stamp=m.trajectory_stamp)
end

function pin_sense!(s,base,result)
    board = s.comparison
    x = result.settings
    kind = x.method=="raw" ? "Corrected RSS" : iterative_label(x)
    preset = isnothing(x.tv) ? "CGNR · L2 $(x.l2)" : "ADMM · TV $(x.l2) · CG $(x.tv.cg) · TV steps $(x.tv.inner)"
    pnp_plan(x) && (preset="ADMM / PnP neighbor v1 $(x.l2) / CG $(x.tv.cg)")
    wavelet_plan(x) && (preset="ADMM / Wavelet L1 $(x.l2) / CG $(x.tv.cg)")
    haskey(x,:options) && (preset*=" / $(x.options.weighting) / $(x.options.normalization)")
    method = "$kind · $(x.method) · $preset · $(result.stats["steps"])/$(x.iterations) iterations"
    x.method=="raw" && (method="RSS · field-aware adjoint")
    meta = (;base.meta...,kind,nc=x.nc,method,peak=result.image.peak,device=result.device,x.controls,x.field,
            basisChanged=x.white || x.nc!=base.meta.nc,white=x.white,
            effective=result.stats["effective"],stop=result.stats["stop"],encoding=result.stats["encoding"])
    p = (;base...,result=result.image,meta)
    pins = copy(board.pins)
    any(a->a.result===base.result && a.meta.kind=="RSS" && !a.meta.crop,pins) || push!(pins,base)
    push!(pins,p)
    length(pins)<=3 && pin_bytes(pins)<=PIN_LIMIT || return false
    board.pins = pins
    board.revision += 1
    if isnothing(board.device) && prefer_cuda(s)
        board.device = start_comparison_device()
    end
    true
end

function sense_job(s,rev,input,x,source,cuda,meter)
    c = s.sense
    result = nothing
    start = time_ns()
    nx,ny,nc=size(input.images)
    try
        native = source=="dat"
        m = native ? s.dat : s.mrd
        e = input.entry
        companion = native ? e.path*".$(only(input.base.meta.group)).trajectory.csv" : nothing
        unchanged() = isnothing(e) || (checked_stamp(m.root,e.path)==e.stamp &&
            (!native || unchanged_trajectory(companion,input.stamp)))
        unchanged() || return
        bytes = if native
            codeunits(JSON.json((;e.path,signature=string(e.stamp),measurement=only(input.base.meta.group),
                                   trajectory=trajectory_payload(input.stamp))))
        else
            isnothing(e) ? UInt8[] : read_source(m.root,e)
        end
        worker = joinpath(@__DIR__,"sense_worker.jl")
        for gpu in (cuda ? (true,false) : (false,))
            args = [gpu ? "cuda" : "cpu",source,string(nx),string(ny),string(nc),
                    string(x.iterations),string(x.l2),x.method]
            isnothing(x.tv) || append!(args,string.([x.tv.cg,x.tv.inner]))
            cmd = compute_command(s,worker,args,meter)
            p = lock(s.lock) do
                (s.stopping || c.revision!=rev) && return nothing
                c.step = 0
                c.process = open(pipeline(cmd;stderr=devnull),"r+")
            end
            isnothing(p) && return
            try
                println(p,JSON.json((;x.controls,x.field,x.options)))
                isnothing(x.field) || write(p,input.fieldmap)
                write(p,Array(input.images))
                isnothing(input.maps) || write(p,Array(input.maps))
                isempty(bytes) || write(p,Int64(length(bytes)),bytes)
                flush(p)
                line = readline(p)
                while startswith(line,"step ")
                    lock(s.lock) do
                        c.revision==rev && (c.step=parse(Int,line[6:end]))
                    end
                    line = readline(p)
                end
                stats = JSON.parse(line)
                v = read!(p,Array{ComplexF32}(undef,nx,ny,1))
                success(p) && all(isfinite,v) && maximum(abs,v)>0 || error("Invalid iterative result")
                unchanged() || return
                image = ViewerResult(v,maximum(abs,v),input.base.result.versions,"")
                device = gpu ? "CUDA GPU" : cuda ? "CPU fallback" : "CPU"
                result = (;image,stats,settings=x,device,elapsed=(time_ns()-start)/1e9)
                break
            catch
                gpu || rethrow()
            finally
                close(p)
            end
        end
    catch
        result = nothing
    finally
        lock(s.lock) do
            finish_solver!(s,meter,result,c.revision!=rev || s.stopping)
            if !s.stopping && c.revision==rev
                c.process = nothing
                if isnothing(result)
                    c.state = :failed
                else
                    c.result = (;result...,pinned=pin_sense!(s,input.base,result))
                    c.state = :ready
                    queue_output!(s,result.image;iterative=result)
                end
            end
        end
    end
end

function sense_request(s,ws,message)
    c,d = s.sense,s.demo
    opt = sense_options(s)
    tile = nothing
    request = startswith(message,"model:") ? split(SubString(message,7),'|';limit=2) : [message]
    parts = split(first(request),':')
    invalid = false
    if !s.stopping && !isnothing(opt) && opt.block=="volume" && ws===s.controller &&
       length(parts)==3 && parts[2]==string(d.id) && parts[3]==string(c.revision)
        try
            volume_sense!(s,parts,request,opt)
        catch
            invalid=true
        end
    elseif !s.stopping && !isnothing(opt) && isnothing(opt.block) && length(parts)>=3 &&
       parts[2]==string(d.id) && parts[3]==string(c.revision)
        if parts[1]=="cgview" && length(parts)==4 && parts[4] in ("phase","magnitude") && c.state==:ready
            tile = (;image=c.result.image,mode=String(parts[4]))
        elseif ws===s.controller && parts[1]=="cgclear"
            reset_sense!(c)
        elseif ws===s.controller && ((parts[1] in ("cg","rss") && length(parts)==7) || (parts[1]=="tv" && length(parts)==9)) &&
               c.state!=:running && s.calibration.state!=:running &&
               parts[4]==string(s.calibration.revision) && (parts[1]=="rss" ? parts[5]=="raw" : parts[5] in opt.choices)
            iterations = tryparse(Int,parts[6])
            l2 = tryparse(Float32,parts[7])
            tv = parts[1]=="tv" ? (cg=tryparse(Int,parts[8]),inner=tryparse(Int,parts[9])) : nothing
            if !isnothing(iterations) && 1<=iterations<=50 && !isnothing(l2) && 0<=l2<=1 &&
                    (isnothing(tv) || (2<=iterations<=20 && l2>0 && tv.cg in 1:20 && tv.inner in 1:50))
                method = String(parts[5])
                config = try
                    plan_request(length(request)==2 ? request[2] : "",method,tv,opt)
                catch
                    nothing
                end
                invalid = isnothing(config) || (method=="raw" && isnothing(config.field))
                input = invalid ? nothing : sense_input(s,opt,method)
                if !isnothing(input)
                    meter=begin_compute!(s,"2D iterative",iterative_bytes(d.file,input,opt.source))
                end
                if !isnothing(input) && meter.allowed
                    reset_sense!(c)
                    rev = c.revision
                    input = (;input...,fieldmap=config.map)
                    x = (;method,iterations,l2,tv,nc=size(input.images,3),input.white,config.controls,config.field,config.options)
                    c.settings = x
                    c.state = :running
                    c.task = @async sense_job(s,rev,input,x,opt.source,prefer_cuda(s),meter)
                end
            end
        end
    end
    r = c.result
    summary = isnothing(r) ? nothing : (;r.stats,r.device,r.elapsed,r.pinned)
    (;opt,c.revision,c.state,c.step,c.settings,summary,invalid),tile
end
