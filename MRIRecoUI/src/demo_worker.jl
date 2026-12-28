# Only the worker loads the scientific stack, using the UI package's dependencies.
include("worker_bootstrap.jl")
MRIRecoUI.include(joinpath(UI_DIR, "src", "phantom.jl"))
using .MRIRecoUI.Phantom: reconstruct, pixels

function report(event)
    println("MRIUI ", event)
    flush(stdout)
end

if !isempty(ARGS) && first(ARGS)=="--cuda"
    popfirst!(ARGS)
    report("cuda")
    dir = joinpath(UI_DIR,"cuda")
    use_cuda_environment()
    include(joinpath(dir,"direct.jl"))
    CUDADirect.CUDA.functional() || error("CUDA unavailable")
    CUDADirect.CUDA.allowscalar(false)
    MRIRecoUI.device_headroom(CUDADirect.CUDA)
    MRIRecoUI.Phantom.accelerator[] = CUDADirect
end

# Complete module loading before dispatch so new bindings are visible on Julia 1.12+.
const file_run = !isempty(ARGS) && first(ARGS) == "file"
const volume_run = !isempty(ARGS) && first(ARGS) in ("radial3d","g3r","spiral3d","g3s","siemens3d")
const radial_run = ARGS in (["radial-dat"],["radial-mrd"])
if volume_run || file_run || radial_run || ARGS == ["coils"]
    MRIRecoUI.include(joinpath(UI_DIR,"src","mrd_reader.jl"))
    MRIRecoUI.include(joinpath(UI_DIR,"src","coils.jl"))
    if radial_run
        MRIRecoUI.include(joinpath(UI_DIR,"src","siemens_reader.jl"))
        MRIRecoUI.include(joinpath(UI_DIR,"src","radial_plane.jl"))
    end
    volume_run && MRIRecoUI.include(joinpath(UI_DIR,"src","radial3d_worker.jl"))
    if volume_run && first(ARGS)=="siemens3d"
        for file in ("siemens_reader","file_plane","siemens_volume_worker")
            MRIRecoUI.include(joinpath(UI_DIR,"src",file*".jl"))
        end
    end
    file_run && MRIRecoUI.include(joinpath(UI_DIR,"src","file_plane.jl"))
end

if (!isempty(ARGS) && first(ARGS)=="lab") || ARGS in (["stack"],["coils"]) || file_run || radial_run || volume_run
    volume = if volume_run
        n=read(stdin,Int64)
        0<=n<=MRIRecoUI.MRD_LIMIT || error("Invalid input")
        first(ARGS)=="siemens3d" ? MRIRecoUI.siemens_volume(MRIRecoUI.JSON.parse(String(read(stdin,n))),report) :
            MRIRecoUI.RadialVolume.run(ARGS,read(stdin,n),report)
    elseif first(ARGS)=="lab"
        P=MRIRecoUI.Phantom
        P.reconstruct_stack(report;lab=P.lab_options(ARGS[2:end])).volume
    elseif radial_run
        n = read(stdin,Int64)
        0<n<=MRIRecoUI.MRD_LIMIT || error("Invalid input")
        bytes = read(stdin,n)
        length(bytes)==n || error("Incomplete input")
        if ARGS==["radial-dat"]
            MRIRecoUI.radial_dat(MRIRecoUI.JSON.parse(String(bytes)),report)
        else
            MRIRecoUI.radial_mrd(bytes,report)
        end
    elseif ARGS == ["coils"]
        n = read(stdin,Int64)
        calibration = if n != 0
            MRIRecoUI.MRDReader.training_maps(read(stdin,n),MRIRecoUI.COIL_GRID)
        end
        MRIRecoUI.Coils.reconstruct(MRIRecoUI.COIL_GRID...,report; imported=calibration)
    elseif first(ARGS) == "file"
        n = read(stdin, Int64)
        bytes = read(stdin,n)
        length(bytes)==n || error("Incomplete snapshot")
        MRIRecoUI.file_plane(bytes,Tuple(parse.(Int,ARGS[2:4])),Tuple(parse.(Int,ARGS[5:7])),report; channels=parse(Int,ARGS[8]))
    else
        MRIRecoUI.Phantom.reconstruct_stack(report).volume
    end
    report("display")
    report("versions $(pkgversion(MRIRecoUI.Phantom.MRIReco)) $(pkgversion(MRIRecoUI.Phantom.FFTW))")
    report("peak $(Sys.maxrss())")
    report("volume")
    write(stdout, MRIRecoUI.Phantom.RecoContract.result(volume))
else
    result = reconstruct(report)
    report("display")
    report(pixels(result.plane))
end
