using Test, LinearAlgebra, Random
include("../src/worker_bootstrap.jl")
for file in ("phantom","coils","sense_solver")
    MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1"
    use_cuda_environment()
    include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end

@testset "R05 masked 3D and explicit XYZ weights" begin
    S = MRIRecoUI.SenseSolver
    M = S.M
    dims = (16,12,8)
    rng = MersenneTwister(42)
    maps = randn(rng,ComplexF32,dims...,3)
    maps ./= sqrt.(sum(abs2,maps;dims=4))
    for cart in (true,false)
        n = cart ? prod(dims) : 512
        tr = cart ? M.CartesianTrajectory3D(Float32,12,16;numSlices=8) :
            M.Trajectory(0.8f0.*rand(rng,Float32,3,n).-0.4f0,32,16;circular=false)
        sig = randn(rng,ComplexF32,n,3)
        a = MRIRecoUI.Phantom.RecoContract.acquisition(tr,reshape([sig],1,1,1),dims)
        w = ComplexF32.(range(0.1,1;length=n)./sqrt(prod(dims)))
        w[1:16:end] .= 0
        encoding = cart ? (;) : (;oversamplingFactor=2.,kernelSize=3)
        sys = S.solve(a,maps,3,0.002;weights3=w,encoding,system=true)
        @test sys.b ≈ vec(sig.*w)
        for tv in (nothing,(cg=3,inner=4))
            ref = isnothing(tv) ? S.solve_cg(sys.A,sys.b,dims,tr,Array,3,0.002,identity,S.TOL) :
                S.solve_tv(sys.A,sys.b,dims,tr,Array,3,0.002,tv,identity,S.TOL,0.1f0,S.TOL,0f0)
            for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,))
                weights3 = isnothing(gpu) ? w : gpu.C(w)
                z = S.solve(a,maps,3,0.002;weights3,encoding,tv,gpu)
                @test size(z.output)==dims
                @test startswith(z.stats.route,isdefined(M,:MRIRecoPlan) ? "multiCoil plan" : "MRIReco operators")
                delta = norm(z.output-ref.output)/norm(ref.output)
                @info "R05 volume" cart tv cuda=!isnothing(gpu) delta
                @test delta < (cart ? 2e-5 : isnothing(gpu) ? 2e-4 : 0.002)
            end
        end
    end
end
