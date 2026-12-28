include("worker_bootstrap.jl")
const U = MRIRecoUI
for name in ("phantom","coils","mrd_reader","siemens_reader","radial_plane","sense_solver","output_writer")
    U.include(joinpath(UI_DIR,"src",name*".jl"))
end
include("echo_scale.jl")
include("echo_registration.jl")
const gpu = if first(ARGS)=="cuda"
    use_cuda_environment()
    include(joinpath(UI_DIR,"cuda","direct.jl"))
    CUDADirect.CUDA.functional() || error("CUDA unavailable")
    CUDADirect.CUDA.allowscalar(false)
    U.device_headroom(CUDADirect.CUDA)
    U.Phantom.accelerator[] = CUDADirect
else
    nothing
end

function reconstruct_echo(a,config,maps;field=nothing)
    S = U.SenseSolver
    method = config["method"]
    if method=="RSS" && !isnothing(field)
        image=S.direct(S.radial(a),field;gpu)
        return image.output,nothing,image.stats
    end
    if isnothing(maps) || method=="RSS"
        stack = U.radial_direct(a.signal,a.nodes,a.t,a.dims,a.fov)
        method=="RSS" && return stack[:,:,1],nothing,nothing
        coils = stack[:,:,2:end]
        maps = isnothing(gpu) ? U.Coils.estimate(coils) : Array(gpu.estimate(gpu.C(coils)))
    end
    tv = method=="CS-TV" ? (cg=config["cg"],inner=config["inner"]) : nothing
    C = U.Phantom.RecoContract
    req = C.request(S.radial(a),gpu;method=isnothing(tv) ? :sense : :tv,channels=a.ids)
    result = C.execute(req,gpu) do acq
        S.solve(acq,maps,config["iterations"],Float32(config["weight"]);gpu,tv,field)
    end
    result.output,maps,result.stats
end

function run_batch(request)
    config = request["config"]
    inputs = request["inputs"]
    joint=get(config,"joint",nothing)
    coupled=!isnothing(joint)
    policy=haskey(config,"mapSpec") ? U.echo_maps(config["mapSpec"]) : nothing
    digests=String[]
    shared_raw=nothing
    prepared=NamedTuple[]
    independent=Matrix{ComplexF32}[]
    stats=nothing
    budget=0
    cap=parse(Int,get(ENV,"MRIUI_WORK_CAP","0"))
    buffer_limit=max(0,min(cap==0 ? typemax(Int) : cap,Int(Sys.free_memory())-256U.MIB))
    available=isnothing(gpu) ? typemax(Int) : Int(gpu.CUDA.free_memory())
    shared=get(config,"shared",true)
    if coupled
        shared && config["method"]=="CG-SENSE" || error("Invalid joint method")
        U.temporal_spec(joint["model"],length(inputs))
    end
    maps_by_image=Array{ComplexF32,3}[]
    images = Matrix{ComplexF32}[]
    rows = NamedTuple[]
    maps = geometry = guide_maps = reference = nothing
    first_pose=nothing
    registration = get(config,"registration",nothing)
    originals = Matrix{ComplexF32}[]
    shifts = NamedTuple[]
    for (i,input) in enumerate(inputs)
        println("echo ",i)
        flush(stdout)
        a = try
            U.radial_dat(input;samples=true)
        catch
            println("invalid")
            return
        end
        if i==1
            first_pose=a.pose
        elseif (shared || coupled || !isnothing(get(config,"dicom",nothing))) && !U.SiemensReader.same_pose(first_pose,a.pose)
            println("geometry")
            return
        end
        p = a.t.provenance
        current = (a.dims,a.fov,a.ids,a.t.ns,a.t.np,a.t.dwell,a.t.source,p.order,p.polarity)
        if coupled
            current=(a.dims,a.fov,a.ids,a.t.source,p.order,p.polarity)
            budget+=6sizeof(a.signal)+4sizeof(a.nodes)+prod(a.dims)*(128+88length(a.ids))
        else
            budget=max(budget,5sizeof(a.signal)+4sizeof(a.nodes)+prod(a.dims)*(128+80length(a.ids)))
        end
        estimate=budget+prod(a.dims)*length(inputs)*(isnothing(registration) ? 16 : 24)
        println("estimate ",estimate," ",coupled ? min(buffer_limit,5*1024^3) : buffer_limit)
        flush(stdout)
        if estimate>buffer_limit || (coupled && estimate>5*1024^3)
            println("budget")
            return
        end
        estimate<available || error("Not enough device memory")
        if length(a.ids)<2 || (i>1 && current!=geometry) || length(inputs)*prod(a.dims)>16_777_216
            println("mismatch")
            return
        end
        geometry = current
        if !shared
            maps=guide_maps=nothing
        end
        field=nothing
        if !isnothing(policy)
            try
                shared && isnothing(registration) || error("Registration required")
                if policy.coils=="csv" && i==1
                    config["method"]!="RSS" || error("No sensitivities for RSS")
                    maps=U.sensitivity_csv(U.echo_sidecar(input["path"],".sens.csv",64U.MIB,digests),a)
                end
                if policy.mode=="each" || (policy.mode=="shared" && i==1)
                    shared_raw=U.echo_sidecar(input["path"],".field.csv",U.FIELD_LIMIT,digests)
                end
                field=U.echo_field(policy,a,shared_raw)
            catch
                println("maps")
                return
            end
        end
        if coupled && isnothing(registration)
            if isnothing(maps)
                coils=U.radial_direct(a.signal,a.nodes,a.t,a.dims,a.fov)[:,:,2:end]
                maps=isnothing(gpu) ? U.Coils.estimate(coils) : Array(gpu.estimate(gpu.C(coils)))
            end
            image=solver=nothing
        else
            image,maps,solver = reconstruct_echo(a,config,maps;field)
        end
        !shared && !isnothing(maps) && config["formats"][1]=='1' && push!(maps_by_image,maps)
        if !isnothing(registration)
            push!(originals,image)
            guide = image
            if registration["guide"]=="CS-TV" && config["method"]!="CS-TV"
                proxy = merge(Dict(config),Dict("method"=>"CS-TV","iterations"=>registration["iterations"],
                    "weight"=>registration["weight"],"cg"=>registration["cg"],"inner"=>registration["inner"]))
                guide,guide_maps,_ = reconstruct_echo(a,proxy,guide_maps)
            end
            if i==1
                reference=guide
                push!(shifts,(;dx=0.,dy=0.,iterations=0,before=1.,after=1.))
            else
                try
                    limit = min(registration["limit"],12minimum(a.dims)/256)
                    shift = EchoRegistration.estimate(reference,guide;limit,iterations=registration["steps"],
                        tolerance=registration["tolerance"])
                    before = EchoRegistration.correlation(first(originals),image)
                    signal = EchoRegistration.translate(a.signal,a.nodes,shift,isnothing(gpu) ? Array : gpu.C)
                    a=(;a...,signal)
                    image,_,solver = reconstruct_echo(a,config,maps)
                    after = EchoRegistration.correlation(first(originals),image)
                    EchoRegistration.require(after>=registration["minimum"] && after>=before-1e-5)
                    push!(shifts,(;shift...,before,after))
                catch err
                    err isa EchoRegistration.Unreliable || rethrow()
                    println("unreliable")
                    return
                end
            end
        end
        if coupled
            push!(prepared,(;acq=U.SenseSolver.radial(a),fov=a.fov,mask=nothing,field))
        else
            push!(images,image)
        end
        push!(rows,(;position=i,file=input["file"],measurement=input["measurement"],te_ms=input["te"],
            solver,channels=length(a.ids),source=a.t.source,provenance=p,dwell_us=a.t.dwell,
            profiles=a.t.np,samples=a.t.ns,mean=coupled ? nothing : sum(x->Float64(abs(x)),image)/length(image)))
    end
    if get(config,"mapHashes",digests)!=digests
        println("maps")
        return
    end
    if coupled
        o=(;method="cg",white=false,rank=size(maps,3),iterations=config["iterations"],
            weight=Float32(config["weight"]),tol=Float32(joint["tol"]))
        te=Float64.(getproperty.(rows,:te_ms))
        run=U.VolumeSolver.echo_reconstruction(prepared,maps,o,te,joint["beta"];gpu,model=joint["model"],compare=true)
        stats=run.stats
        for i in eachindex(rows)
            img=run.output[:,:,i]
            push!(images,img)
            push!(independent,run.baseline[:,:,i])
            rows[i]=(;rows[i]...,solver=nothing,mean=sum(x->Float64(abs(x)),img)/length(img))
        end
    end
    scale = echo_scale(images,config["percentile"];shared)
    at(i)=shared ? scale : (;peak=scale.peak[i],window=scale.window[i])
    method = config["method"]
    formats = config["formats"]
    device = request["device"]
    meta = (;method,stats,config,mapHashes=digests,device,scale,rows,shifts,julia=string(VERSION),mrireco=string(pkgversion(U.SenseSolver.M)),
        axes=["x","y",shared ? "echo" : "image"],maps=isnothing(maps) ? "none" : !isnothing(policy) && policy.coils=="csv" ? "imported receiver maps" : shared ? "smooth maps from first echo" : "per image")
    O = U.OutputWriter
    dicom=get(config,"dicom",nothing)
    save = formats!="000" || !isnothing(dicom)
    dir = save ? mkdir(joinpath(request["stage"],method)) : ""
    if save
        if !isnothing(dicom)
            info=try
                U.DerivedDICOM.export_series(dir,images,dicom,method;times=shared ? getproperty.(rows,:te_ms) : nothing,
                    peak=scale.peak,fov=geometry[2],registered=!isempty(shifts))
            catch
                println("geometry")
                return
            end
            meta=(;meta...,dicom_export=info)
        end
        write(joinpath(dir,"settings.json"),U.JSON.json(meta))
        for (flag,name) in zip(formats,("julia","png","numpy"))
            flag=='1' && mkdir(joinpath(dir,name))
        end
    end
    if formats[1]=='1'
        file = joinpath(dir,"julia","series.jld2")
        O.JLD2.jldopen(file,"w") do f
            coupled && (f["independent"] = cat(independent...;dims=3))
            f["shared_scale"] = shared
            shared && (f["te_ms"] = getproperty.(rows,:te_ms))
            if !isempty(originals)
                f["unaligned"] = cat(originals...;dims=3)
                f["shift_xy_px"] = hcat(([s.dx,s.dy] for s in shifts)...)
            end
            f["gain"] = scale.gain
            f["peak"] = scale.peak
            f["settings_json"] = U.JSON.json(meta)
            f["magnitude"] = cat((abs.(img) for img in images)...;dims=3)
            f["codes"] = cat((echo_codes(img,at(i)) for (i,img) in enumerate(images))...;dims=3)
            if !isnothing(maps)
                f["image"] = cat(images...;dims=3)
                f["maps"] = shared ? maps : cat(maps_by_image...;dims=4)
            end
        end
        O.JLD2.jldopen(file,"r") do f
            f["gain"]==scale.gain && (!shared || f["te_ms"]==getproperty.(rows,:te_ms)) || error("Timing mismatch")
            if !isempty(originals)
                f["unaligned"]==cat(originals...;dims=3) || error("Original image mismatch")
            end
            raw,codes = f["magnitude"],f["codes"]
            for (i,img) in enumerate(images)
                raw[:,:,i]==abs.(img) && codes[:,:,i]==echo_codes(img,at(i)) || error("Scale mismatch")
            end
        end
    end
    previews = String[]
    prior = String[]
    comparison=String[]
    nx,ny = size(first(images))
    sx,sy = min(nx,128),min(ny,128)
    function preview(mag,i)
        plane = mag[round.(Int,range(1,nx,length=sx)),round.(Int,range(1,ny,length=sy))]
        bytes2hex(vec(round.(UInt8,255 .* clamp.(plane ./ at(i).window,0,1))))
    end
    for (i,img) in enumerate(images)
        stem = (shared ? "echo-" : "image-")*lpad(i,3,'0')
        mag = abs.(img)
        formats[2]=='1' && O.png(joinpath(dir,"png",stem*".png"),mag,0,at(i).window)
        if formats[3]=='1'
            base = joinpath(dir,"numpy",stem)
            O.npy(base*"-magnitude.npy",mag)
            O.npy(base*"-codes.npy",echo_codes(img,at(i)))
            isnothing(maps) || O.npy(base*"-complex.npy",img)
        end
        push!(previews,preview(mag,i))
        if coupled
            push!(comparison,preview(abs.(independent[i]),i))
            formats[3]=='1' && O.npy(joinpath(dir,"numpy",stem*"-independent.npy"),independent[i])
            formats[2]=='1' && O.png(joinpath(dir,"png",stem*"-independent.png"),abs.(independent[i]),0,at(i).window)
        end
        if !isempty(originals)
            original = originals[i]
            push!(prior,preview(abs.(original),i))
            formats[2]=='1' && O.png(joinpath(dir,"png",stem*"-unaligned.png"),abs.(original),0,at(i).window)
            formats[3]=='1' && O.npy(joinpath(dir,"numpy",stem*"-unaligned.npy"),original)
        end
    end
    println("result ",U.JSON.json((;scale,device,method,stats,mapSpec=get(config,"mapSpec",nothing),mapHashes=digests,peakRSS=Sys.maxrss(),comparison,sx,sy,previews,prior,shifts,grid=[nx,ny,1],channels=length(geometry[3]),engine=string(pkgversion(U.SenseSolver.M)),
        means=getproperty.(rows,:mean),times=getproperty.(rows,:te_ms))))
end
request=U.JSON.parse(readline(stdin))
if !isnothing(get(request["config"],"joint",nothing))
    for name in ("espirit","volume_solver")
        U.include(joinpath(UI_DIR,"src",name*".jl"))
    end
end
run_batch(request)
