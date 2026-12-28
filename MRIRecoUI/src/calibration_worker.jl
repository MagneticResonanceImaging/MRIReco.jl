include("worker_bootstrap.jl")
for file in ("mrd_reader","espirit")
    MRIRecoUI.include(joinpath(UI_DIR,"src",file*".jl"))
end
if first(ARGS)=="cuda"
    use_cuda_environment()
    import CUDA
    CUDA.functional() || error("CUDA unavailable")
    CUDA.allowscalar(false)
    MRIRecoUI.device_headroom(CUDA)
end

function run_calibration()
    C = MRIRecoUI.Calibration
    nx,ny,nc,rank = parse.(Int,ARGS[2:5])
    input = read!(stdin,Array{ComplexF32}(undef,nx,ny,nc))
    n = read(stdin,Int64)
    0<=n<=MRIRecoUI.MRD_LIMIT || error("Invalid length")
    W = n>0 ? C.noise_basis(read(stdin,n),Tuple(parse.(Int,ARGS[6:8])),nc) : nothing
    result = C.calibrate(input,rank;W,device=first(ARGS)=="cuda" ? CUDA.CuArray : Array,
                         solver=first(ARGS)=="cuda" ? (isdefined(CUDA,:cuSOLVER) ? CUDA.cuSOLVER : CUDA.CUSOLVER) : nothing)
    println(MRIRecoUI.JSON.json((;result.stats...,peakRSS=Sys.maxrss())))
    write(stdout,result.images,result.maps,result.values,result.basis)
    flush(stdout)
end

try
    run_calibration()
catch err
    err isa MRIRecoUI.Calibration.Rejected || rethrow()
    println(MRIRecoUI.JSON.json((;error=string(err.reason))))
end
