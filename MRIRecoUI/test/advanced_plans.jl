using Test, LinearAlgebra
isdefined(Main,:MRIRecoUI) || include("../src/worker_bootstrap.jl")
for (sym,file) in ((:Phantom,"phantom"),(:Coils,"coils"),(:SenseSolver,"sense_solver"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1" && !isdefined(Main,:CUDADirect)
    isdefined(Main,:use_cuda_environment) || include("../cuda/environment.jl")
    use_cuda_environment()
    include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end
@testset "M20 programmatic reference" begin
    U=MRIRecoUI
    S=U.SenseSolver
    M=S.M
    grid=(32,32)
    f=U.Coils.training(grid...,3)
    a=f.acq
    tv=(cg=4,inner=6)
    λ=0.002f0
    for (p,admm) in (("wavelet",false),("l2",true),("custom",true))
        @test_throws Exception U.plan_options("density","absolute",p,admm,grid)
    end
    @test_throws Exception U.plan_options("density","absolute","wavelet",true,(31,32))
    @test_throws Exception U.plan_options("other","absolute","tv",true,grid)
    @test_throws Exception U.plan_options("density","other","tv",true,grid)
    @test_throws Exception U.plan_options("density","measurement","pnp",true,grid)
    @test_throws Exception S.neighbor_prior(0.5f0,grid,0.1f0)
    @test S.neighbor_filter(ones(Float32,grid))==ones(Float32,grid)
    impulse=zeros(Float32,grid)
    impulse[3,4]=1
    @test S.neighbor_filter(impulse)[3,4]==0.5f0
    @test sum(S.neighbor_filter(impulse))==1
    for p in ("pnp","wavelet","l2","tv")
        options=U.plan_options("uniform","absolute",p,p!="l2",grid)
        inner=p=="l2" ? nothing : tv
        run(gpu,ab)=S.solve(a,f.truth,4,λ;gpu,tv=inner,options,absTol=ab)
        cpu=run(nothing,1f-6)
        @test cpu.stats.effective≈λ
        @test run(nothing,0f0).output≈cpu.output rtol=2e-4
        if isdefined(M,:MRIRecoPlan)
            algo=S.iterative_plan(grid,Array,reshape(f.truth,grid...,1,3),4,λ,inner,S.TOL,0.1f0,S.TOL,1f-6,(;);absolute=true,wavelet=p=="wavelet",pnp=p=="pnp")
            # Uniform and density weights agree for a fully sampled Cartesian grid.
            @test reshape(Array(M.reconstruct(algo,a)),grid)≈cpu.output rtol=2e-5
        end
        if get(ENV,"MRIUI_TEST_CUDA","")=="1"
            z=run(CUDADirect,0f0)
            delta=norm(cpu.output-z.output)/norm(cpu.output)
            @info "M20 CUDA" p delta z.stats.storage
            @test delta<2e-4
        end
    end
    nodes=zeros(Float32,2,16,30)
    for j in 1:30,i in 1:16
        nodes[:,i,j].=(cospi(j/15),sinpi(j/15)).*(0.45*((i-1)/15)^2)
    end
    signal=ComplexF32[cis(i*j/100) for i in 1:480,j in 1:3]
    t=(;np=30,ns=16,count=480,dwell=2.,radialBlock=nothing)
    radial=S.radial((;signal,nodes,t,dims=grid,fov=(160.,120.,5.)))
    options=U.plan_options("uniform","absolute","l2",false,grid)
    sys=S.solve(radial,f.truth,4,λ;system=true,weights3=fill(ComplexF32(1/32),480))
    @test sys.b≈vec(signal)./32
    ref=S.solve_cg(sys.A,sys.b,grid,M.trajectory(radial),Array,4,λ,identity,S.TOL;normalize=M.NoNormalization())
    for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,))
        z=S.solve(radial,f.truth,4,λ;gpu,options)
        @test z.output≈ref.output rtol=2e-4
    end
end
