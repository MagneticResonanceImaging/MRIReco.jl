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

@testset "V08 volumetric encoding and coil basis" begin
    U=MRIRecoUI
    V=U.VolumeSolver
    M=V.M
    R=U.SenseSolver
    rng=MersenneTwister(12)
    grid=(16,12,8)
    nc=3
    images=randn(rng,ComplexF32,grid...,nc)
    o=(;method="cg",rank=2,passes=1,cutoff=0.01f0,white=true,density="iterative",diters=3,
        os=2.,kernel=3,iterations=3,weight=0.001f0,tol=1f-5,innerTol=1f-5,absTol=0f0,rho=0.1f0,cg=3,inner=4)
    cov=ComplexF32[2 im 0;-im 2 0;0 0 3]
    W=U.Calibration.whitening(cov,3)
    @test W'*cov*W≈I atol=1e-5
    @test_throws Exception U.Calibration.whitening(zeros(3,3),3)
    @test_throws Exception V.estimate(zero(images),1,0.01f0)
    for cart in (true,false)
        n=cart ? prod(grid) : 512
        tr=cart ? M.CartesianTrajectory3D(Float32,12,16;numSlices=8) :
            M.Trajectory(0.8f0.*rand(rng,Float32,3,n).-0.4f0,32,16;circular=false)
        signal=randn(rng,ComplexF32,n,nc)
        acq=U.Phantom.RecoContract.acquisition(tr,reshape([signal],1,1,1),grid)
        p=(;acq,fov=(160.,120.,80.),mask=cart ? trues(grid) : nothing,weights=nothing)
        if cart
            p.mask[1,:,:].=false
            @test all(iszero,reshape(V.density(p,o,nothing),grid)[1,:,:])
        end
        field=(;map=im.*randn(rng,Float32,grid).*250f0,echo=7.5,dwell=10.)
        for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,))
            D=isnothing(gpu) ? Array : gpu.C
            S=typeof(D{ComplexF32}(undef,0))
            cmap,_=R.field_encoding(acq,field,D)
            @test length(tr.times)==n
            base=only(M.encodingOps_simple(acq,grid;S))
            op=R.device_field(base,tr,cmap,D,S)
            x=D(randn(rng,ComplexF32,prod(grid)))
            y=D(randn(rng,ComplexF32,n))
            @test dot(op*x,y)≈dot(x,op'*y) rtol=0.002
            # A delta sees only the field at its own voxel. This checks sign and time scale independently of adjointness.
            point=zeros(ComplexF32,grid)
            point[3,5,6]=1
            impulse=D(vec(point))
            expected=Array(base*impulse).*exp.(-field.map[3,5,6].*tr.times)
            @test Array(op*impulse)≈expected rtol=1e-5
            uniform=(;field...,map=fill(ComplexF32(0,2pi*100),grid))
            _,phase=R.field_encoding(acq,uniform,D)
            @test Array(phase)≈cis.(-2pi*100 .* tr.times) rtol=1e-5
            for method in ("cg","tv","rss")
                opts=(;o...,method)
                a=V.reconstruct(p,images,opts;W,gpu,field)
                @test size(a.output)==grid && all(isfinite,a.output)
                @test 0<a.stats.energy<=1
                @test maximum(abs.(sum(abs2,a.maps;dims=4).-1))<1e-4
                @test method=="rss" || !isempty(a.stats.residuals)
                if !isnothing(gpu)
                    ref=V.reconstruct(p,images,opts;W,field)
                    delta=norm(abs.(a.output).-abs.(ref.output))/norm(ref.output)
                    @info "V08 CPU/CUDA relative magnitude difference" cart method delta
                    @test delta<0.01
                end
                flush(stdout)
            end
        end
    end
end
