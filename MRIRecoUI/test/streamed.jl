using Test, LinearAlgebra, Random
if !isdefined(@__MODULE__,:MRIRecoUI)
    include("../src/worker_bootstrap.jl")
end
for (sym,file) in ((:Phantom,"phantom"),(:MRDReader,"mrd_reader"),(:Coils,"coils"),(:Calibration,"espirit"),
                   (:SenseSolver,"sense_solver"),(:VolumeSolver,"volume_solver"),(:RadialVolume,"radial3d_worker"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1" && !isdefined(@__MODULE__,:CUDADirect)
    isdefined(@__MODULE__,:use_cuda_environment) || include("../cuda/environment.jl")
    use_cuda_environment()
    include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end

@testset "Cartesian full-rank coil streaming" begin
    V=MRIRecoUI.VolumeSolver
    M=V.M
    grid=(16,12,8)
    rng=MersenneTwister(777)
    nc=5
    images=randn(rng,ComplexF32,grid...,nc)
    signal=randn(rng,ComplexF32,prod(grid),nc)
    tr=M.CartesianTrajectory3D(Float32,12,16;numSlices=8)
    acq=MRIRecoUI.Phantom.RecoContract.acquisition(tr,reshape([signal],1,1,1),grid)
    mask=trues(grid)
    mask[1:3,:,:].=false
    mask[:,2,3].=false
    p=(;acq,fov=(160.,120.,80.),mask,weights=nothing)
    for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,)),method in ("cg","tv")
        o=(;method,rank=nc,passes=1,cutoff=0.01f0,white=false,density="iterative",diters=3,
          os=2.,kernel=3,iterations=3,weight=0.001f0,tol=1f-5,innerTol=1f-5,absTol=0f0,rho=0.1f0,cg=3,inner=4)
        D=isnothing(gpu) ? Array : gpu.C
        y=V.streamed_solve(p,images,o,D,identity)
        x=V.reconstruct(p,images,o;gpu)
        @test y.maps≈x.maps rtol=1f-5
        @test y.output≈x.output rtol=1f-4
        @test y.stats.effective≈x.stats.effective rtol=1f-5
        @test y.stats.energy==1 && y.stats.coilBlock==1
    end
end
