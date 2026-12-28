# Opt-in, synthetic, no disk output. Measure after package import and CUDA initialization.
using MRIRecoUI, LinearAlgebra
const U=MRIRecoUI
for file in ("phantom","mrd_reader","radial3d_worker")
    U.include(joinpath(pkgdir(U),"src",file*".jl"))
end
include("../cuda/environment.jl")
use_cuda_environment()
include("../cuda/direct.jl")
const GPU=CUDADirect
const CUDA=GPU.CUDA
CUDA.allowscalar(false)
include("cuda_meter.jl")
const C=U.Phantom.RecoContract
const M=U.Phantom.MRIReco

function summarize(f,label)
    reset,peak=peak_meter()
    times=Float64[]
    peaks=Int[]
    result=nothing
    for i in 0:5
        result=nothing
        GC.gc()
        CUDA.synchronize()
        reset()
        timed=@timed begin
            result=f()
            CUDA.synchronize()
        end
        if i==0
            println(label," first_ms=",1000timed.time," compile_ms=",1000timed.compile_time)
        else
            push!(times,1000timed.time)
            push!(peaks,coalesce(peak(),0))
        end
    end
    sort!(times)
    println(label," warm_ms=",times," pool_high_bytes=",maximum(peaks)," process_peak_bytes=",Sys.maxrss())
    flush(stdout)
    result
end

function measure(n)
    grid=(n,n,n)
    # Bound both the CPU reference and CUDA inputs before allocating.
    if Sys.free_memory()<160n^3 || CUDA.free_memory()<80n^3
        println(n," skipped: insufficient memory headroom")
        return
    end
    acq=summarize("prepare-$n") do
        tr=M.CartesianTrajectory3D(Float32,n,n;numSlices=n)
        k=zeros(ComplexF32,n^3,1)
        k[1]=1+0.2im
        k[n^3÷3]=2-0.3im
        C.acquisition(tr,reshape([k],1,1,1),grid;fov=(160.,160.,160.))
    end
    dev=summarize(()->Array(C.gpu_direct(acq,GPU,identity)),"CUDA-$n")
    host=summarize(()->C.native_direct(acq),"CPU-$n")
    error=norm(vec(host).-vec(dev))/norm(host)
    println(n," relative_complex_error=",error)
    @assert error<1e-3
    src=(;geometry=U.Volume3D.Geometry(grid,(160.,160.,160.)),data=dev,peak=maximum(abs,dev),channels=1,echoes=1)
    summarize(()->U.JSON.json(U.Multiplanar.render(src,grid.÷2,1,1,false)),"preview-$n")
end
println(CUDA.name(CUDA.device())," Julia ",VERSION," CUDA ",pkgversion(CUDA)," MRIReco ",pkgversion(M))
for n in (64,128,256)
    measure(n)
    GC.gc()
    CUDA.reclaim()
end
b=U.Radial3D.lesson(:out,1024,4)
dev=summarize(()->U.RadialVolume.reconstruct(b;gpu=GPU,simulate=true),"CUDA-radial-64x4")
host=summarize(()->U.RadialVolume.reconstruct(b;simulate=true),"CPU-radial-64x4")
delta=norm(host.-dev)/norm(host)
println("radial relative_complex_error=",delta)
@assert delta<1e-3
