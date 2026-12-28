include("worker_bootstrap.jl")
const U=MRIRecoUI
for f in ("phantom","mrd_reader","coils","file_plane","radial3d_worker","espirit","sense_solver","volume_solver")
    U.include(joinpath(UI_DIR,"src",f*".jl"))
end
if popfirst!(ARGS)=="cuda"
    use_cuda_environment()
    include(joinpath(UI_DIR,"cuda","direct.jl"))
    CUDADirect.CUDA.functional() || error("CUDA unavailable")
    CUDADirect.CUDA.allowscalar(false)
    U.device_headroom(CUDADirect.CUDA)
    U.Phantom.accelerator[]=CUDADirect
end
if first(ARGS)=="siemens3d"
    U.include(joinpath(UI_DIR,"src","siemens_reader.jl"))
    U.include(joinpath(UI_DIR,"src","siemens_volume_worker.jl"))
end

function job()
    request=U.JSON.parse(readline(stdin))
    x=request["settings"]
    gpu=U.Phantom.accelerator[]
    if !isnothing(gpu)
        gpu.CUDA.free_memory()>x["bytes"] || error("Device memory estimate exceeded")
    else
        Sys.free_memory()>x["bytes"] || error("Host memory estimate exceeded")
    end
    grid=Tuple(Int.(request["grid"]))
    nc=Int(request["nc"])
    o=(;stream=get(x,"stream",false),method=x["method"],rank=x["rank"],passes=x["passes"],cutoff=Float32(x["cutoff"]),
        white=x["white"],density=x["density"],diters=x["diters"],os=Float64(x["os"]),kernel=x["kernel"],
        iterations=x["iterations"],weight=Float32(x["weight"]),cg=x["cg"],inner=x["inner"],
        tol=Float32(x["tol"]),rho=Float32(x["rho"]),innerTol=Float32(x["innerTol"]),absTol=Float32(x["absTol"]))
    field=if !isnothing(x["field"])
        f=x["field"]
        (;map=read!(stdin,Array{ComplexF32}(undef,grid)),dwell=f["dwell"],echo=f["echo"],accuracy=get(x,"accuracy",1e-7))
    end
    bytes=read(stdin,read(stdin,Int64))
    images=read!(stdin,Array{ComplexF32}(undef,grid...,nc))
    W=o.white ? U.Calibration.noise_basis(bytes,Tuple(request["key"]),nc) : nothing
    progress(i)=(println("step ",i);flush(stdout))
    if haskey(x,"echoes")
        args=copy(ARGS)
        cart=first(args)=="file"
        unit=cart ? "" : args[3]
        family=first(args)=="spiral3d" ? Symbol(args[4]) : :other
        rowspec=x["echoes"]
        U.MRDReader.inspect(bytes;unit,family,consume=(rows,m,plans)->begin
            h=rows[first(plans[first(rowspec)["i"]]).index].head
            for e in rowspec
                i=e["i"]
                k=m.preparation.options[i].key
                k==(request["key"][1],e["contrast"],request["key"][3]) || error("Echo selection changed")
                for line in plans[i]
                    b=rows[line.index].head
                    U.MRDReader.signature(h)==U.MRDReader.signature(b) &&
                        U.MRDReader.same_pose(U.MRDReader.spatial_pose(h),U.MRDReader.spatial_pose(b)) ||
                        error("Incompatible coil order or spatial pose")
                end
            end
        end)
        ps=map(rowspec) do e
            if cart
                k=request["key"]
                U.file_plane(bytes,(k[1],e["contrast"],k[3]),grid;channels=nc,prepare=true)
            else
                args[2]=string(e["i"])
                U.RadialVolume.run(args,bytes,identity;prepare=true)
            end
        end
        r=U.VolumeSolver.echo_reconstruction(ps,images,o,[e["te"] for e in rowspec],x["beta"];gpu,progress,model=get(x,"model","full"))
        println(U.JSON.json((;r.stats...,peakRSS=Sys.maxrss())))
        write(stdout,r.output,r.maps)
        return
    end
    p=if first(ARGS)=="file"
        U.file_plane(bytes,Tuple(parse.(Int,ARGS[2:4])),grid;channels=nc,prepare=true)
    elseif first(ARGS)=="siemens3d"
        U.siemens_volume(U.JSON.parse(String(bytes)),identity;prepare=true)
    else
        U.RadialVolume.run(ARGS,bytes,identity;prepare=true)
    end
    r=U.VolumeSolver.reconstruct(p,images,o;gpu=U.Phantom.accelerator[],W,field,progress)
    println(U.JSON.json((;r.stats...,peakRSS=Sys.maxrss())))
    write(stdout,r.output,r.maps)
end
job()
