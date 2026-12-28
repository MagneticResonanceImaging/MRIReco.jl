using Test, LinearAlgebra, Random
if !isdefined(@__MODULE__,:MRIRecoUI)
    include("../src/worker_bootstrap.jl")
end
for (sym,file) in ((:Phantom,"phantom"),(:MRDReader,"mrd_reader"),(:Coils,"coils"),(:Calibration,"espirit"),
                   (:SenseSolver,"sense_solver"),(:VolumeSolver,"volume_solver"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1" && !isdefined(@__MODULE__,:CUDADirect)
    isdefined(@__MODULE__,:use_cuda_environment) || include("../cuda/environment.jl")
    use_cuda_environment()
    include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end
isdefined(MRIRecoUI,:file_plane) || MRIRecoUI.include(joinpath(@__DIR__,"../src/file_plane.jl"))
isdefined(@__MODULE__,:multichannel_fixture) || include("multichannel_fixture.jl")

@testset "V09 coupled encoding and independent limit" begin
    U=MRIRecoUI
    V=U.VolumeSolver
    rng=MersenneTwister(19)
    systems=[(;A=randn(rng,ComplexF32,n,8),b=ones(ComplexF32,n)) for n in (10,14,16)]
    A=V.echo_operator(systems,[1,2,5],0.2,Array).A
    x=randn(rng,ComplexF32,24)
    y=randn(rng,ComplexF32,56)
    @test dot(A*x,y)≈dot(x,A'*y) rtol=1e-5
    @test_throws Exception V.echo_operator(systems,[1,1,5],0.2,Array)
    mktempdir() do dir
        path=joinpath(dir,"echo.mrd")
        grid=(32,24,6)
        f=multichannel_fixture(path;grid,gains=(1f0,0.5f0,0.25f0))
        bytes=read(path)
        ps=[U.file_plane(bytes,(0,i,0),grid;channels=2,prepare=true) for i in 0:2]
        o=(;method="cg",rank=2,white=false,passes=0,cutoff=0f0,iterations=10,weight=0f0,tol=1f-5)
        reference=nothing
        for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,))
            run(p,b)=V.echo_reconstruction(p,f.source,o,[1.,2.,4.],b;gpu).output
            base=run(ps,0f0)
            @test norm(base[:,:,:,2])/norm(base[:,:,:,1])≈0.5 rtol=1e-4
            @test norm(base[:,:,:,3])/norm(base[:,:,:,1])≈0.25 rtol=1e-4
            for model in ("poly-1","poly-2","bins-1.1.2")
                B=V.temporal_basis([1.,2.,4.],model)
                @test B'*B≈I atol=1e-6
                sub=V.echo_reconstruction(ps,f.source,o,[1.,2.,4.],0f0;gpu,model)
                expected=reshape(reshape(base,:,3)*B*B',size(base))
                @test sub.output≈expected rtol=2e-4
            end
            result=V.echo_reconstruction(ps,f.source,o,[1.,2.,4.],0.1f0;gpu)
            joint=result.output
            @test startswith(result.stats.route,isdefined(V.M,:MRIRecoPlan) ? "multiCoilMultiEcho" : "MRIReco operators")
            @test result.stats.te==[1.,2.,4.]
            separate=[(;p...,mask=trues(grid)) for p in ps]
            @test run(separate,0.1f0)≈joint rtol=2e-5
            @test run(reverse(ps),0f0)≈reverse(base;dims=4) rtol=2e-5
            @test_throws Exception run([ps[1],(;ps[2]...,fov=(1.,2.,3.)),ps[3]],0.1f0)
            @test_throws Exception V.echo_reconstruction(ps,f.source,o,[2.,1.,4.],0.1f0;gpu)
            # Independent full-grid oracle for the weighted temporal penalty.
            dif=Float32[-1 1 0;0 -1 1]
            normal=I+0.1f0*dif'*Diagonal(Float32[1.5,0.75])*dif
            @test reshape(joint,:,3)≈reshape(base,:,3)/Matrix(normal) rtol=2e-5
            regularized=V.echo_reconstruction(ps,f.source,(;o...,weight=0.1f0),[1.,2.,4.],0f0;gpu)
            @test regularized.output≈base./1.1f0 rtol=2e-5
            @test regularized.stats.effective==0.1f0
            changed=[ps[1],ps[1],ps[3]]
            @test run(changed,0f0)[:,:,:,1]≈base[:,:,:,1]
            @test norm(run(changed,0.1f0)[:,:,:,1]-joint[:,:,:,1])>0.001norm(base[:,:,:,1])
            @test run(ps,1f-8)≈base rtol=1e-4
            isnothing(reference) || @test joint≈reference rtol=1e-4
            reference=joint
        end
    end
end

@testset "V09 unequal non-Cartesian readouts" begin
    V=MRIRecoUI.VolumeSolver
    M=V.M
    grid=(16,12,8)
    rng=MersenneTwister(22)
    images=randn(rng,ComplexF32,grid...,3)
    ps=map((32,40)) do count
        n=count*16
        tr=M.Trajectory(0.8f0.*rand(rng,Float32,3,n).-0.4f0,count,16;circular=false)
        data=randn(rng,ComplexF32,n,3)
        acq=V.C.acquisition(tr,reshape([data],1,1,1),grid)
        (;acq,fov=(160.,120.,80.),mask=nothing,weights=nothing)
    end
    o=(;method="cg",rank=2,white=false,passes=1,cutoff=0f0,iterations=3,weight=0.001f0,tol=1f-5,
        os=2.,kernel=3,density="iterative",diters=3)
    cpu=V.echo_reconstruction(ps,images,o,[1.,3.],0.01f0)
    @test size(cpu.output)==(grid...,2)
    @test startswith(cpu.stats.route,isdefined(M,:MRIRecoPlan) ? "multiCoil plan per echo" : "MRIReco operators")
    @test 0<cpu.stats.energy<1
    if get(ENV,"MRIUI_TEST_CUDA","")=="1"
        gpu=V.echo_reconstruction(ps,images,o,[1.,3.],0.01f0;gpu=CUDADirect)
        delta=norm(abs.(gpu.output).-abs.(cpu.output))/norm(cpu.output)
        @info "V09 CPU/CUDA non-Cartesian relative magnitude difference" delta
        @test delta<0.01
    end
end

@testset "M19 shared 2D CG and binned reference" begin
    V=MRIRecoUI.VolumeSolver
    f=MRIRecoUI.Coils.training(32,24,3)
    grid=(32,24)
    tr=V.M.trajectory(f.acq)
    ps=map((1f0,0.5f0,0.25f0)) do gain
        signal=only(f.acq.kdata).*gain
        acq=V.C.acquisition(tr,reshape([signal],1,1,1),grid)
        (;acq,fov=(160.,120.,5.),mask=nothing)
    end
    o=(;method="cg",rank=3,white=false,iterations=10,weight=0f0,tol=1f-5)
    for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,))
        run=V.echo_reconstruction(ps,f.truth,o,[1.,2.,3.],0.;gpu,compare=true,model="bins-1.1.2")
        @test run.baseline[:,:,2]≈run.baseline[:,:,1].*0.5f0 rtol=1e-4
        @test run.output[:,:,1]≈run.baseline[:,:,1].*0.75f0 rtol=1e-4
        @test run.output[:,:,2]==run.output[:,:,1]
        @test run.output[:,:,3]≈run.baseline[:,:,3] rtol=1e-4
        @test run.stats.model=="bins-1.1.2"
    end
end
