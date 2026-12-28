function volume_contrasts(m,f,cart)
    choices=NamedTuple[]
    (f.example || get(f,:siemens3d,false) || isnothing(m.summary)) && return choices
    for (i,item) in enumerate(m.summary["preparation"]["options"])
        sl,contrast,rep=item["key"]
        sl==f.key[1] && rep==f.key[3] || continue
        if cart
            isnothing(item["block"]) && item["preview"]["channels"]==f.channels || continue
            bytes=0
        else
            report=m.summary["volume"]["reports"][i]
            kind=get(f,:spiral3d,false) ? "spiral" : "radial"
            !isnothing(get(report,kind,nothing)) && isnothing(report[kind]["block"]) && report["channels"]==f.channels || continue
            bytes=report[kind]["bytes"]
        end
        push!(choices,(;i,contrast,bytes,reference=contrast==f.key[2]))
    end
    choices
end

function series_settings(x,opt,series)
    x.method=="cg" && !x.white && isnothing(x.field) || error("Use unwhitened CG without B0")
    args=split(series,',')
    4<=length(args)<=10 && args[1]=="confirmed" || error("Confirm TE correspondence")
    terms=split(args[2],'/';limit=2)
    model=length(terms)==1 ? "full" : String(terms[2])
    temporal_spec(model,length(args)-2)
    beta=parse(Float32,terms[1])
    0<=beta<=1 || error("Invalid coupling")
    echoes=map(args[3:end]) do row
        pair=split(row,'=')
        length(pair)==2 || error("Invalid TE")
        group=only(filter(a->a.i==parse(Int,pair[1]),opt.contrasts))
        te=parse(Float64,pair[2])
        1e-6<=te<=10000 || error("Invalid TE")
        (;group...,te)
    end
    sort!(echoes;by=e->e.te)
    allunique(e.i for e in echoes) && any(e.reference for e in echoes) &&
        all(>=(1e-6),diff([e.te for e in echoes])) || error("Invalid TE order")
    bytes=x.bytes+sum(e.bytes+opt.nx*opt.ny*opt.nz*(128+40opt.nc) for e in echoes)
    bytes<=5*1024^3 || error("Echo memory budget exceeded")
    (;x...,bytes,echoes,beta,model)
end

function volume_options(s,f)
    grid=(f.dims...,f.depth)
    m=s.mrd
    native=get(f,:siemens3d,false)
    cart=native ? f.family=="cartesian" : !volume_job(f)
    noise=!native && !f.example && !isnothing(m.summary) && haskey(m.summary,"preparation") &&
        m.summary["preparation"]["counts"]["noise"]>0
    # Bound both the retained source and the per-iteration buffers.
    vox=prod(grid)
    fixed=vox*(cart ? 208 : 384)+(cart ? 0 : get(f,:bytes,0))
    percoil=88vox
    limit=clamp(div(5*1024^3-fixed,percoil),0,f.channels)
    supported=limit>=2 && vox*f.channels<=160_000_000
    (;stream=supported && cart && limit<f.channels,block=supported ? "volume" : "volumeBudget",nx=grid[1],ny=grid[2],nz=grid[3],
      contrasts=volume_contrasts(m,f,cart),nc=f.channels,limit,fixed,percoil,cart,noise,dwell=something(get(f,:dwell,nothing),0.0),
      samples=cart ? grid[1] : f.samples,radial=native ? f.family=="radial" : get(f,:radial3d,false))
end

function volume_settings(text,opt)
    parts=split(text,'~';limit=2)
    opts,model=split(first(parts),';';limit=2)
    args=split(opts,',')
    length(args)==12 || error("Invalid controls")
    method,rank,passes,cutoff,white,it,weight,cg,inner,density,diters,kernel=args
    rank,passes,iterations,cg,inner,diters,kernel=parse.(Int,(rank,passes,it,cg,inner,diters,kernel))
    weight,cutoff=parse.(Float32,(weight,cutoff))
    stream=get(opt,:stream,false) && rank==opt.nc && method in ("cg","tv") && white=="0" && length(parts)==1
    method in ("rss","cg","tv") && (stream || 2<=rank<=opt.limit) && 0<=passes<=8 && 0<=cutoff<=0.5 &&
        (white=="0" || (white=="1" && opt.noise)) && 1<=iterations<=50 && 0<=weight<=1 &&
        1<=cg<=20 && 1<=inner<=50 && 1<=diters<=20 && 2<=kernel<=4 &&
        (method!="tv" || (2<=iterations<=20 && weight>0)) &&
        (density=="iterative" || (density=="geometry" && opt.radial)) || error("Invalid volume settings")
    os,controls=split(model,';';limit=2)
    settings=split(os,',')
    length(settings) in (1,2) || error("Invalid expansion controls")
    accuracy=length(settings)==1 ? 1e-7 : parse(Float64,settings[2])
    accuracy in (1e-5,1e-6,1e-7) || error("Invalid expansion tolerance")
    os=parse(Float64,first(settings))
    os in (1.5,2.) || error("Unsupported oversampling")
    cfg=field_config(controls,opt)
    stream && !isnothing(cfg.field) && error("Streaming does not support field correction")
    x=(;accuracy,stream,bytes=opt.fixed+opt.percoil*(stream ? 2 : rank),method=String(method),rank,passes,cutoff,white=white=="1",iterations,weight,cg,inner,
        density=String(density),diters,kernel,os,cfg.controls...,cfg.field)
    length(parts)==2 && (x=series_settings(x,opt,last(parts)))
    x,cfg.map
end

# Check the host copies before starting a worker. CPU fallback also needs the
# working set that would have been allocated on the device.
function volume_headroom(grid,nc,x,gpu;available=Sys.free_memory())
    outputs=max(1,length(get(x,:echoes,())))
    host=sizeof(ComplexF32)*prod(grid)*(nc+x.rank+outputs)
    available>host+(gpu ? 0 : x.bytes)
end

function volume_sense_job(s,rev,f,entry,sig,source,x,map,cuda,meter)
    c=s.sense
    result=nothing
    started=time_ns()
    try
        native=get(f,:siemens3d,false)
        root=native ? s.dat.root : s.mrd.root
        unchanged()=isnothing(entry) || (checked_stamp(root,entry.path)==entry.stamp &&
            (!native || isnothing(sig) || unchanged_trajectory("",sig)))
        unchanged() || return
        bytes=if native
            codeunits(JSON.json((;entry.path,signature=string(entry.stamp),f.measurement,f.selection,
                f.zerofill,trajectory=isnothing(sig) ? nothing : trajectory_payload(sig))))
        else
            isnothing(entry) ? UInt8[] : read_source(root,entry)
        end
        grid=(f.dims...,f.depth)
        for gpu in (cuda ? (true,false) : (false,))
            volume_headroom(grid,f.channels,x,gpu) || return
            cmd=compute_command(s,joinpath(@__DIR__,"volume_solver_worker.jl"),
                [gpu ? "cuda" : "cpu",volume_arguments(f)...],meter)
            p=lock(s.lock) do
                (s.stopping || c.revision!=rev) && return nothing
                c.step=0
                c.process=open(pipeline(cmd;stderr=devnull),"r+")
            end
            isnothing(p) && return
            try
                println(p,JSON.json((;grid,nc=f.channels,settings=x,key=get(f,:key,()))))
                isnothing(map) || write(p,map)
                write(p,Int64(length(bytes)),bytes)
                for z in f.depth+1:size(source,3)
                    write(p,view(source,:,:,z))
                end
                flush(p)
                line=readline(p)
                while startswith(line,"step ")
                    lock(s.lock) do
                        c.revision==rev && (c.step=parse(Int,line[6:end]))
                    end
                    line=readline(p)
                end
                stats=JSON.parse(line)
                lock(()->!s.stopping && c.revision==rev,s.lock) || return
                shape=haskey(x,:echoes) ? (grid...,length(x.echoes)) : grid
                image=read!(p,Array{ComplexF32}(undef,shape))
                maps=read!(p,Array{ComplexF32}(undef,grid...,x.rank))
                success(p) && all(isfinite,image) && maximum(abs,image)>0 && all(isfinite,maps) ||
                    error("Invalid 3D result")
                unchanged() || return
                device=gpu ? "CUDA GPU" : cuda ? "CPU fallback" : "CPU"
                result=(;image,maps,stats,device,pinned=false,peak=maximum(abs,image),elapsed=(time_ns()-started)/1e9)
                break
            catch
                gpu || rethrow()
            finally
                close(p)
            end
        end
    catch
        result=nothing
    finally
        lock(s.lock) do
            finish_solver!(s,meter,result,c.revision!=rev || s.stopping)
            if c.revision==rev && !s.stopping
                c.process=nothing
                c.result=result
                c.state=isnothing(result) ? :failed : :ready
                isnothing(result) || queue_volume!(s,result)
            end
        end
    end
end

function volume_sense!(s,parts,request,opt)
    d,c=s.demo,s.sense
    f=d.file
    if first(parts)=="cgclear"
        reset_sense!(c)
        if s.workspace.project.state!=:replaying
            device="fallback" in d.events ? "CPU fallback" : "cuda" in d.events ? "CUDA GPU" : "CPU"
            s.workspace.project.draft=try
                volume_draft(s,nothing,device)
            catch
                nothing
            end
        end
    elseif first(parts)=="vol" && length(request)==2 && c.state!=:running
        x,map=volume_settings(request[2],opt)
        m=get(f,:siemens3d,false) ? s.dat : s.mrd
        entry=f.example ? nothing : only(filter(e->e.id==m.selected,m.entries))
        raw=isnothing(entry) || get(f,:siemens3d,false) ? 0 : entry.stamp.size
        meter=begin_compute!(s,"3D iterative",x.bytes+raw)
        meter.allowed || return
        reset_sense!(c)
        c.settings=x
        c.state=:running
        rev,sig,source=c.revision,m.trajectory_stamp,d.result.volume
        c.task=@async volume_sense_job(s,rev,f,entry,sig,source,x,map,prefer_cuda(s),meter)
    end
end
