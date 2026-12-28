using MRIRecoUI
const U=MRIRecoUI
for f in ("phantom","mrd_reader","radial3d_worker")
 U.include(joinpath(pkgdir(U),"src",f*".jl"))
end
include(joinpath(pkgdir(U),"cuda","environment.jl"))
use_cuda_environment()
include(joinpath(pkgdir(U),"cuda","direct.jl"))
CUDADirect.CUDA.allowscalar(false)
function run(mode,n,nc)
 b=U.Radial3D.lesson(mode,n,nc)
 cpu=@timed U.RadialVolume.reconstruct(b;simulate=true)
 gpu=@timed U.RadialVolume.reconstruct(b;simulate=true,gpu=CUDADirect)
 src=[abs(U.Radial3D.object(i,j,k,0,nc)) for i in 1:64,j in 1:64,k in 1:64]
 delta=sqrt(sum(abs2,cpu.value-gpu.value)/sum(abs2,cpu.value))
 rmse=sqrt(sum(abs2,src.-abs.(gpu.value[:,:,1:64]))/length(src))
 @show mode n nc cpu.time gpu.time delta rmse
 @assert delta<0.002
 flush(stdout)
 GC.gc()
 CUDADirect.CUDA.reclaim()
 rmse
end
run(:out,1024,4)
q=run(:full,1024,1)
f=run(:full,4096,1)
@assert f<q
