using Test, LinearAlgebra
if !isdefined(@__MODULE__,:MRIRecoUI)
    if "--integrated" in ARGS
        import MRIReco
        const MRIRecoUI = MRIReco._ui_module()
    else
        import MRIRecoUI
    end
end
if get(ENV,"MRIUI_R03_CUDA","0")=="1"
    if !isdefined(@__MODULE__,:CUDADirect)
        include("../cuda/environment.jl")
        use_cuda_environment()
        include("../cuda/direct.jl")
    end
    CUDADirect.CUDA.functional() || error("CUDA required")
    CUDADirect.CUDA.allowscalar(false)
end

@testset "R03 channel order and device residency" begin
    U=MRIRecoUI
    C=U.ChannelImages
    M=U.MRIReco
    V=U.VolumeAdjoint
    gpu=get(ENV,"MRIUI_R03_CUDA","0")=="1" ? CUDADirect : nothing
    D=isnothing(gpu) ? Array : gpu.C
    x=ComplexF32[(c+0.1z+e+2r)*cis(i+j+0.2c) for i=1:8,j=1:6,z=1:3,e=1:2,c=1:5,r=1:2]
    reference=sqrt.(sum(abs2,x;dims=5))
    device=D(x)
    reduced=C.rss(device)
    @test reduced isa D
    @test size(reduced)==(8,6,3,2,1,2)
    @test Array(reduced)≈reference rtol=2e-6
    @test Array(device)==x
    @test_throws ArgumentError C.pack(device)
    @test_throws ArgumentError C.rss(zeros(ComplexF32,2,2,1,1,0,1))
    @test_throws ArgumentError C.finish!(zeros(ComplexF32,2,2,1,1,2,1),identity)
    for nc in (1,2,5)
        image=x[:,:,:,1:1,1:nc,1:1]
        events=String[]
        result=C.pack(D(image),event->push!(events,event))
        @test result isa D
        planes=reshape(Array(result),8,6,3,:)
        @test size(planes,4)==nc+(nc>1)
        @test planes[:,:,:,end-nc+1:end]==reshape(image,8,6,3,nc)
        @test events==(nc==1 ? String[] : ["combine"])
        if nc>1
            @test planes[:,:,:,1]≈reshape(sqrt.(sum(abs2,image;dims=5)),8,6,3) rtol=2e-6
        end
    end
    @test V.full_density(Float32[2,3],2,:sqrt)==Float32[4,9]
    @test V.full_density(Float32[2,3],2,:full)==Float32[2,3]
    @test_throws ArgumentError V.full_density(Float32[2,3],2,:guess)
    @test_throws ArgumentError V.full_density(Float32[2,3],4,:full)
    @test_throws ArgumentError V.full_density(Float32[Inf,1],2,:sqrt)
    @test_throws ArgumentError V.full_density(Float32[0,1],2,:full)
    @test_throws ArgumentError V.full_density(Float32[floatmax(Float32)],1,:sqrt)
    @test V.plan((64,64,64),262144,4).block===nothing
    @test V.plan((512,512,512),262144,4).block==:memory
    @test V.plan((16,12),128,2).block==:size
    project=U.ProjectSession()
    project.draft=:previous
    preview=(;demo=(;file=(;radial3d=true)),workspace=(;project))
    @test U.queue_output!(preview,nothing)===nothing
    @test isnothing(project.draft)
    # Two phase-distinct channels with identical magnitude. Scaling the full
    # weights by four must scale both channels and the RSS image exactly once.
    grid=(16,12,8)
    nodes=Float32[0.32sin(0.27i*j) for i=1:3,j=1:128]
    tr=M.Trajectory(nodes,8,16;circular=false)
    signal=ComplexF32[cis(i*0.1+c*0.4) for i=1:128,c=1:2]
    a=M.AcquisitionData([tr],reshape([signal],1,1,1);encodingSize=grid,fov=(160.,120.,80.))
    w=ones(Float32,128)
    baseline=V.reconstruct(a,w;convention=:full)
    events=Symbol[]
    full=V.reconstruct(a,4w;convention=:full,gpu,trace=x->push!(events,x))
    root=V.reconstruct(a,2w;convention=:sqrt,gpu)
    @test events==(isnothing(gpu) ? Symbol[] : [:density_upload,:signal_upload,:result_download])
    @test size(full)==(16,12,24)
    @test full≈root rtol=2e-5
    @test full≈4baseline rtol=0.002
    @test full[:,:,17:24]≈cis(0.4).*full[:,:,9:16] rtol=2e-5
    @test full[:,:,1:8]≈sqrt(2).*abs.(full[:,:,9:16]) rtol=2e-5
    @test_throws ErrorException V.reconstruct(a,w;convention=:full,gpu=(;CUDA=(;free_memory=()->0)))
    if !isnothing(gpu)
        for cart in (true,false)
            dims=(16,12)
            t=cart ? M.CartesianTrajectory(Float32,12,16) : M.Trajectory(nodes[1:2,:],8,16;circular=true)
            n=cart ? 192 : 128
            k=ComplexF32[cis(0.1j+0.5c) for j=1:n,c=1:15]
            acq=M.AcquisitionData([t],reshape([k],1,1,1);encodingSize=dims)
            empty!(events)
            z=gpu.direct(acq,identity;trace=x->push!(events,x))
            @test z isa D
            @test size(z)==(16,12,16)
            @test events==(cart ? [:signal_upload] : [:device_density,:signal_upload,:device_shutter])
            @test Array(z)[:,:,1]≈sqrt.(sum(abs2,Array(z)[:,:,2:end];dims=3))[:,:,1] rtol=2e-6
            cart || @test all(iszero,Array(z)[1,1,:])
        end
    end
end
