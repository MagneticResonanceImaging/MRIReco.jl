# Pins retain immutable result buffers, never acquisition handles or raw data.
const PIN_LIMIT = 192 * 1024^2
mutable struct Comparison
    revision::Int
    pins::Vector{NamedTuple}
    device::Union{Nothing,Base.Process}
    io::ReentrantLock
end
Comparison() = Comparison(0,NamedTuple[],nothing,ReentrantLock())

function clear_comparison!(b)
    empty!(b.pins)
    b.revision += 1
    p = b.device
    b.device = nothing
    isnothing(p) || !process_running(p) || kill(p)
end

function pin_bytes(pins)
    seen = Base.IdSet{Any}()
    total = 0
    for p in pins
        v = p.result.volume
        v in seen && continue
        push!(seen,v)
        total += sizeof(v)
    end
    total
end

function capture_pin(s,i,mode,crop)
    d = s.demo
    d.state == :ready || return
    r,f = d.result,d.file
    nx,ny,n = size(r.volume)
    1<=i<=n && mode in ("magnitude","phase") || return
    depth = isnothing(f) ? (isnothing(d.coils) ? n : 1) : f.depth
    nc = isnothing(f) ? (isnothing(d.coils) ? 1 : d.coils.count) : f.channels
    column,z = divrem(i-1,depth)
    block = nc==1 ? -1 : cld(column,nc)
    block==0 && mode=="phase" && return
    channel = column==0 ? 0 : mod1(column,nc)
    kind = block<0 ? "Image" : block==0 ? "RSS" : block==1 ? "Channel" :
           block==2 ? "Estimated map" : d.coils.imported ? "Imported map" : "Reference map"
    radial = !isnothing(f) && hasproperty(f,:radial)
    native = radial && f.dat
    group = isnothing(f) ? () : radial ? (f.measurement,) : f.key
    source = if isnothing(f)
        isnothing(d.coils) ? :phantom : :coils
    elseif f.example
        :example
    else
        m = native ? s.dat : s.mrd
        j = findfirst(x->x.id==m.selected,m.entries)
        isnothing(j) && return
        entry = m.entries[j]
        (entry.path,entry.stamp,m.trajectory_stamp)
    end
    method = radial ? "Adjoint NUFFT · density · circular FOV" : "Cartesian direct"
    input = isnothing(f) ? (nc==1 ? "Phantom" : "Coil practice") :
            f.example ? "Example MRD" : native ? "Siemens" : "MRD"
    sampling = radial ? "$(f.source) · $(f.profiles) × $(f.samples) · $(f.variable ? "variable" : "uniform") Δk" :
               isnothing(f) ? "Full grid" : "Readout center $(first(f.centers))"
    device = "fallback" in d.events ? "CPU fallback" : "cuda" in d.events ? "CUDA GPU" : "CPU"
    peak = block>=2 ? 1f0 : r.peak
    units = mode=="phase" ? "rad" : block>=2 ? "sensitivity" : "signal"
    meta = (; run=d.id,grid=(nx,ny,depth),z=z+1,mode,crop,kind,channel,nc,units,peak,
             input,group,method,sampling,device,orientation="X right · Y down",r.versions)
    (; result=r,source,offset=column*depth,meta)
end

function mismatch(a,b)
    x,y = a.meta,b.meta
    x.grid==y.grid || return "Different encoded grids"
    x.orientation==y.orientation || return "Different orientations"
    x.crop==y.crop || return "Different crops"
    a.source==b.source && x.group==y.group || return "Registration is unverified across sources or groups"
    x.mode==y.mode && x.units==y.units || return "Different representations or units"
    endswith(x.kind,"map")==endswith(y.kind,"map") || return "Sensitivity and image data are different representations"
    if any(k->k in ("CG-SENSE","CS-TV","CS-Wavelet","PnP","Corrected RSS"),(x.kind,y.kind))
        all(k->k in ("RSS","CG-SENSE","CS-TV","CS-Wavelet","PnP","Corrected RSS"),(x.kind,y.kind)) || return "Select two combined magnitudes"
        (get(x,:basisChanged,false) || get(y,:basisChanged,false)) && return "Transformed coil basis"
    elseif (x.kind=="RSS")!=(y.kind=="RSS")
        return "RSS and channel images have different scaling"
    end
    x.mode=="phase" && (x.channel!=y.channel || x.kind!=y.kind) && return "Different phase references"
    nothing
end

function comparison_request(s,ws,message)
    b = s.comparison
    error = nothing
    request = nothing
    parts = split(message,':')
    if length(parts)>=2 && parts[2]==string(b.revision) && !s.stopping
        cmd = parts[1]
        if cmd=="tiles" && length(parts)==6 && !isempty(b.pins)
            zs = tryparse.(Int,parts[3:5])
            pair = tryparse(Int,parts[6])
            if all(i->!isnothing(zs[i]) && 1<=zs[i]<=b.pins[i].meta.grid[3],eachindex(b.pins)) &&
               !isnothing(pair) && (pair==0 || 2<=pair<=length(b.pins))
                request = (;pins=copy(b.pins),zs,pair,device=b.device,io=b.io,
                           cuda=prefer_cuda(s))
            end
        elseif ws===s.controller
            if cmd=="pin" && length(parts)==6 && parts[3]==string(s.demo.id) && parts[6] in ("0","1")
                i = tryparse(Int,parts[4])
                p = isnothing(i) ? nothing : capture_pin(s,i,String(parts[5]),parts[6]=="1")
                if !isnothing(p)
                    if length(b.pins)>=3 || pin_bytes([b.pins...,p])>PIN_LIMIT
                        error = "Remove a pin to stay within three results and 192 MiB."
                    else
                        push!(b.pins,p)
                        b.revision += 1
                        if length(b.pins)==2 && prefer_cuda(s) && isnothing(b.device)
                            b.device = start_comparison_device()
                        end
                    end
                end
            elseif cmd=="remove" && length(parts)==3
                i = tryparse(Int,parts[3])
                if !isnothing(i) && checkbounds(Bool,b.pins,i)
                    deleteat!(b.pins,i)
                    isempty(b.pins) ? clear_comparison!(b) : (b.revision += 1)
                end
            elseif cmd=="unpin" && length(parts)==2
                clear_comparison!(b)
            end
        end
    end
    (; b.revision,items=[p.meta for p in b.pins],bytes=pin_bytes(b.pins),error),request
end

function start_comparison_device()
    worker = joinpath(@__DIR__,"..","cuda","compare.jl")
    cmd = `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(dirname(Base.active_project())) $worker`
    try
        open(pipeline(cmd;stderr=devnull),"r+")
    catch
        nothing
    end
end

function difference(q,a,b,x,y)
    phase = a.meta.mode=="phase"
    pa,pb = a.meta.peak,b.meta.peak
    if !isnothing(q.device)
        data = lock(q.io) do
            p = q.device
            process_running(p) || return
            try
                write(p,Int64(length(x)),UInt8(phase),pa,pb,Array(x),Array(y))
                flush(p)
                return read!(p,Matrix{Float32}(undef,size(x)))
            catch
                process_running(p) && kill(p)
                nothing
            end
        end
        isnothing(data) || return data,"CUDA GPU"
    end
    delta(x,y,pa,pb,phase),q.cuda ? "CPU fallback" : "CPU"
end

function comparison_tiles(q)
    isnothing(q) && return
    planes = [view(p.result.volume,:,:,p.offset+q.zs[i]) for (i,p) in enumerate(q.pins)]
    images = [display_plane(p.result,(p.offset+q.zs[i],p.meta.mode);scale=p.meta.peak)
              for (i,p) in enumerate(q.pins)]
    j = q.pair
    j==0 && return (;images,q.zs,j)
    a,b = q.pins[1],q.pins[j]
    reason = mismatch(a,b)
    q.zs[1]!=q.zs[j] && (reason="Select the same slice")
    isnothing(reason) || return (;images,q.zs,j,reason)
    d,device = difference(q,a,b,planes[1],planes[j])
    nx,ny = size(d)
    mx,my = a.meta.crop ? (nx÷8,ny÷8) : (0,0)
    peak = maximum(view(d,1+mx:nx-mx,1+my:ny-my))
    values = peak==0 ? zeros(UInt16,size(d)) : round.(UInt16,65535 .* clamp.(d ./ peak,0f0,1f0))
    pixels = bytes2hex(reinterpret(UInt8,vec(hton.(values))))
    (;images,q.zs,j,peak,device,pixels)
end
