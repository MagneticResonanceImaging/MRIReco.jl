using Test, MRIRecoUI
include("../examples/radial3d.jl")
for (sym,file) in ((:Phantom,"phantom"),(:RadialVolume,"radial3d_worker"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1"
    include("../cuda/environment.jl")
    use_cuda_environment()
    isdefined(@__MODULE__,:CUDADirect) || include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end

@testset "V05 spherical adjoint and RSS" begin
    U=MRIRecoUI
    R=U.MRDReader
    A=U.Radial3D
    W=U.RadialVolume
    relative(a,b)=sqrt(sum(abs2,a-b)/sum(abs2,b))
    @test A.plan((512,512,512),128,21).block==:memory
    @test A.plan((15,16,16),128,1).block==:size
    @test A.plan((64,64,64),4096*64,4).block===nothing
    @test_throws Exception A.lesson(:out,99,1)
    for mode in (:full,:out)
        b=A.lesson(mode,1024,1)
        @test A.review(b).mode==mode
        b.sampling.xyz[:,5].=b.sampling.xyz[:,4]
        @test A.review(b).block==:order
    end
    for (nc,mode) in ((1,:full),(2,:out))
        mktempdir() do dir
            f=radial_example(dir;nc,mode)
            bytes=read(f.out)
            @test only(f.summary.volume.reports).radial.mode==mode
            b=R.inspect(bytes;consume=(rows,m,p)->R.volume_block(rows,m,only(p);unit=m.volume.unit))
            @test b.signal==reshape(f.signal,:,nc)
            @test b.sampling.xyz==reshape(f.xyz,3,:)
            a=A.analyze(b)
            @test all(>(0),a.weights)
            # Closed form shell mass and independent, centered DFT adjoint.
            mass=mode==:out ? 4pi*0.45^3/3 : 2pi*(0.45^3+(0.45*7/8)^3)/3
            @test sum(a.weights)≈mass rtol=1e-5
            x=W.run(["radial3d","1","cycles/pixel"],bytes,identity)
            y=reshape(x,f.grid...,:)
            nodes=b.sampling.xyz
            reference=[sum(a.weights[j]*b.signal[j,1]*cispi(2.0*sum(Float64(nodes[k,j])*
                (i[k]-f.grid[k]÷2-1) for k in 1:3)) for j in eachindex(a.weights)) for i in CartesianIndices(f.grid)]
            err=relative(y[:,:,:,1+(nc>1)],reference)
            @info "V05 direct DFT" mode nc err
            @test err<0.002
            @test argmax(abs.(y[:,:,:,1]))==CartesianIndex(11,6,6)
            if nc>1
                @test y[:,:,:,1]≈sqrt.(abs2.(y[:,:,:,2])+abs2.(y[:,:,:,3]))
            end
            if get(ENV,"MRIUI_TEST_CUDA","")=="1"
                cuda=W.reconstruct(b;gpu=CUDADirect)
                delta=relative(cuda,x)
                @info "V05 CUDA vs CPU" mode nc delta
                @test delta<0.002
            end
            b.sampling.xyz[1,4]+=0.1f0
            @test A.review(b).block==:direction
            @test_throws Exception W.reconstruct(b)
        end
    end
end
