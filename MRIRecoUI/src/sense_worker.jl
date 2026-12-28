include("worker_bootstrap.jl")
const U = MRIRecoUI
for name in ("phantom","coils","sense_solver")
    U.include(joinpath(UI_DIR,"src",name*".jl"))
end
if ARGS[2]!="cartesian"
    for name in ("mrd_reader","siemens_reader","radial_plane")
        U.include(joinpath(UI_DIR,"src",name*".jl"))
    end
end
if first(ARGS)=="cuda"
    use_cuda_environment()
    include(joinpath(UI_DIR,"cuda","direct.jl"))
    CUDADirect.CUDA.functional() || error("CUDA unavailable")
    CUDADirect.CUDA.allowscalar(false)
    U.device_headroom(CUDADirect.CUDA)
end

function run_sense()
    gpu = first(ARGS)=="cuda" ? CUDADirect : nothing
    nx,ny,nc,iterations = parse.(Int,ARGS[3:6])
    weight = parse(Float32,ARGS[7])
    config = U.JSON.parse(readline(stdin))
    Set(keys(config))==Set(["field","controls","options"]) &&
        Set(keys(config["controls"]))==Set(String.(keys(U.DEFAULT_CONTROLS))) ||
        error("Review the solver controls.")
    info = config["field"]
    field = isnothing(info) ? nothing : (;echo=info["echo"],dwell=info["dwell"],
        map=read!(stdin,Matrix{ComplexF32}(undef,nx,ny)))
    knobs = (;(k=>Float32(config["controls"][String(k)]) for k in keys(U.DEFAULT_CONTROLS))...)
    images = read!(stdin,Array{ComplexF32}(undef,nx,ny,nc))
    maps = if ARGS[8]=="raw"
        nothing
    elseif ARGS[8]=="smooth"
        isnothing(gpu) ? U.Coils.estimate(images) : gpu.estimate(gpu.C(images))
    else
        read!(stdin,similar(images))
    end
    acq = if ARGS[2]=="cartesian"
        U.SenseSolver.cartesian(images,isnothing(gpu) ? Array : gpu.C)
    else
        n = read(stdin,Int64)
        0<n<=U.MRD_LIMIT || error("Invalid length")
        bytes = read(stdin,n)
        length(bytes)==n || error("Incomplete input")
        a = ARGS[2]=="dat" ? U.radial_dat(U.JSON.parse(String(bytes));samples=true) :
                             U.radial_mrd(bytes;samples=true)
        if !isnothing(field) && !isnothing(get(a,:adc,nothing))
            field = (;field...,adc=a.adc)
        end
        U.SenseSolver.radial(a)
    end
    tick(i) = (println("step ",i); flush(stdout))
    tv = length(ARGS)==10 ? (cg=parse(Int,ARGS[9]),inner=parse(Int,ARGS[10])) : nothing
    plan=config["options"]
    Set(keys(plan))==Set(["weighting","normalization","penalty"]) || error("Unknown plan key")
    options=U.plan_options(plan["weighting"],plan["normalization"],plan["penalty"],!isnothing(tv),(nx,ny))
    C = U.Phantom.RecoContract
    method = isnothing(maps) ? :field : isnothing(tv) ? :sense : :tv
    req = C.request(acq,gpu;method,options=(:reconSize=>(nx,ny),:device=>Symbol(first(ARGS))))
    result = C.execute(req,gpu) do a
        isnothing(maps) ? U.SenseSolver.direct(a,field;gpu) :
            U.SenseSolver.solve(a,maps,iterations,weight;gpu,progress=tick,tv,field,options,knobs...)
    end
    encoding = U.SenseSolver.encoding_label(acq,field,gpu)
    seriesLimit = !isnothing(field) && !all(==(first(field.map)),field.map) &&
                  maximum(abs,U.SenseSolver.M.trajectory(acq).times)*maximum(abs,field.map)>1
    println(U.JSON.json((;result.stats...,encoding,seriesLimit,peakRSS=Sys.maxrss())))
    write(stdout,result.output)
    flush(stdout)
end
run_sense()
