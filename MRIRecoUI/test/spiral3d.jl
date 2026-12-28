using Test, MRIRecoUI
import FFTW
include("../examples/spiral3d.jl")
for (sym,file) in ((:Phantom,"phantom"),(:RadialVolume,"radial3d_worker"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1"
    include("../cuda/environment.jl")
    use_cuda_environment()
    isdefined(@__MODULE__,:CUDADirect) || include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end

@testset "V06 spiral volume" begin
    U=MRIRecoUI
    R,S,W=U.MRDReader,U.Spiral3D,U.RadialVolume
    M=W.M
    relative(a,b)=sqrt(sum(abs2,a-b)/sum(abs2,b))
    @test_throws Exception S.lesson(:unknown,4,1)
    for mode in (:stack,:cones)
        @test S.review(S.lesson(mode,16,4)).mode==mode
    end
    for mode in (:stack,:cones,:spiral)
        nc=mode==:spiral ? 1 : 2
        mktempdir() do dir
            f=spiral_example(dir;mode,nc)
            bytes=read(f.out)
            a=only(f.summary.volume.reports).spiral
            @test a.mode==mode
            b=R.inspect(bytes;consume=(rows,m,p)->R.volume_block(rows,m,only(p);unit=m.volume.unit,family=m.volume.family))
            nodes=S.nodes(b)
            grid=f.grid
            @test nodes==reshape(f.xyz,3,:)
            @test b.signal==reshape(f.signal,:,nc)
            x=W.run(["spiral3d","1","cycles/pixel","other"],bytes,identity)
            y=reshape(x,grid...,:)
            tr=M.Trajectory(nodes,a.profiles,a.ns;circular=false)
            acq=U.Phantom.RecoContract.acquisition(tr,reshape([b.signal],1,1,1),grid;fov=b.geometry.fov_mm)
            w=only(M.samplingDensity(acq,grid)).^2
            op=only(M.encodingOps_simple(acq,grid;slice=1,oversamplingFactor=2.0,kernelSize=3))
            point=zeros(ComplexF32,grid)
            point[11,6,6]=cis(0.4)/sqrt(nc)
            @test relative(op*vec(point),b.signal[:,1])<0.002
            phase(i,j,d)=cispi(2.0*sum(Float64(nodes[k,j])*(i[k]-grid[k]÷2-1) for k in 1:d))
            term(i,j,d)=w[j]*b.signal[j,1]*phase(i,j,d)
            ref=[sum(term(i,j,3) for j in eachindex(w)) for i in CartesianIndices(grid)]
            err=relative(y[:,:,:,1+(nc>1)],ref)
            @info "Explicit DFT" mode err
            @test err<0.002
            @test argmax(abs.(y[:,:,:,1]))==CartesianIndex(11,6,6)
            if mode==:stack
                planes=[sum(term(i,j,2) for j in (i[3]-1)*128+1:i[3]*128) for i in CartesianIndices(grid)]
                fftref=FFTW.fftshift(FFTW.bfft(FFTW.ifftshift(planes,3),3),3)
                @test relative(fftref,ref)<1e-10
            end
            if nc>1
                @test y[:,:,:,1]≈sqrt.(abs2.(y[:,:,:,2])+abs2.(y[:,:,:,3]))
            end
            if get(ENV,"MRIUI_TEST_CUDA","")=="1"
                events=Symbol[]
                cuda=W.reconstruct(b;spiral=true,gpu=CUDADirect,trace=e->push!(events,e))
                delta=relative(cuda,x)
                @info "CUDA vs CPU" mode delta
                @test delta<0.002
                @test events==[:device_density,:signal_upload,:result_download]
            end
            if mode==:stack
                b.sampling.xy[1,end]+=1f-4
                @test S.review(b).block==:partitions
            else
                b.sampling.xyz[:,5].=b.sampling.xyz[:,4]
                @test S.review(b).block==:progression
            end
            @test_throws Exception W.reconstruct(b;spiral=true)
        end
    end
end
