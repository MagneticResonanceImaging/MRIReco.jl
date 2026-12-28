# Optional synchronized comparison. Run before and after with the same Julia project.
using MRIRecoUI
const U = MRIRecoUI
for file in ("phantom","coils","mrd_reader","radial3d_worker")
    U.include(joinpath(pkgdir(U),"src",file*".jl"))
end
include("../cuda/environment.jl")
use_cuda_environment()
include("../cuda/direct.jl")
const G = CUDADirect
const CUDA = G.CUDA
CUDA.allowscalar(false)
import MRICoilSensitivities

include("cuda_meter.jl")

function measure(f,name)
    CUDA.synchronize()
    cold = @elapsed begin
        f()
        CUDA.synchronize()
    end
    f()
    CUDA.synchronize()
    reset,peak = peak_meter()
    times,allocs,counts,highs = Float64[],Int[],Int[],Union{Missing,Int}[]
    for _ in 1:10
        GC.gc(false)
        CUDA.synchronize()
        reset()
        stats = CUDA.@timed begin
            f()
            CUDA.synchronize()
        end
        push!(times,1000stats.time)
        push!(allocs,stats.gpu_bytes)
        push!(counts,stats.gpu_memstats.alloc_count)
        push!(highs,peak())
    end
    sort!(times)
    println(name," first_ms=",round(1000cold;digits=3)," median_ms=",round((times[5]+times[6])/2;digits=3),
            " p95_ms=",round(times[10];digits=3)," alloc_bytes=",maximum(allocs),
            " allocations=",maximum(counts)," pool_high=",maximum(highs))
    flush(stdout)
end

function benchmark()
    println(CUDA.name(CUDA.device())," Julia ",VERSION," CUDA ",pkgversion(CUDA))
    a=U.Coils.training(128,128,15).acq
    x=G.C(reshape(a.kdata[1],128,128,1,1,15,1))
    measure("mergeChannels") do
        MRICoilSensitivities.mergeChannels(x)
    end
    measure("fused RSS") do
        sqrt.(sum(abs2,x;dims=5))
    end
    measure("Cartesian 128x128x15") do
        Array(G.direct(a,identity))
    end
    b=U.Radial3D.lesson(:out,1024,4)
    measure("Radial 64x64x64x4") do
        U.RadialVolume.reconstruct(b;gpu=G,simulate=true)
    end
end
benchmark()
