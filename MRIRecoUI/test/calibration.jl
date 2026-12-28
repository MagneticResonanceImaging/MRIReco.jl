using MRIRecoUI, Test
for (name,file) in ((:Phantom,"phantom"),(:MRDReader,"mrd_reader"),(:Coils,"coils"),(:Calibration,"espirit"))
    isdefined(MRIRecoUI,name) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
isdefined(@__MODULE__,:multichannel_fixture) || include("multichannel_fixture.jl")

@testset "MRIRecoUI M12" begin
    U = MRIRecoUI
    C = U.Calibration
    f = U.Coils.training(32,32,4)
    images = f.source .* f.truth
    a = C.calibrate(images,4)
    repeat = C.calibrate(images,4)
    @test a.maps ≈ repeat.maps
    @test a.stats.retained==repeat.stats.retained
    @test a.stats.energy≈1
    ref = C.MRICoilSensitivities.espirit(f.k[5:28,5:28,:],(32,32),(4,4);use_poweriterations=false)
    @test maximum(abs,abs.(a.maps)-abs.(ref)) < 2f-4
    @test sum(abs2,sum(conj.(a.maps).*images;dims=3))/sum(abs2,images) > 0.99
    @test all(v->iszero(v) || abs(v-1)<1f-4,U.Coils.rss(a.maps))
    compressed = C.calibrate(images,2)
    @test reshape(compressed.images,:,2) ≈ reshape(images,:,4)*compressed.basis
    @test compressed.stats.energy ≈ sum(abs2,compressed.images)/sum(abs2,images)
    @test 0.8 < compressed.stats.energy < 1
    @test size(compressed.maps)==(32,32,2)
    @test_throws C.Rejected C.calibrate(images,1)
    @test_throws C.Rejected C.calibrate(images[1:20,:,:],3)
    @test_throws C.Rejected C.calibrate(zero(images),3)
    for bad in ([1 1;1 1],[1 2;2 1],[1 1;0 1],[1 NaN;NaN 1],[1 0;0 1e-9])
        @test_throws C.Rejected C.whitening(bad,2)
    end
    cov = ComplexF64[2 im; -im 3]
    W = C.whitening(cov,2)
    @test W'*cov*W ≈ [1 0;0 1] atol=1e-5
    mktempdir() do dir
        path = joinpath(dir,"test.mrd")
        f = multichannel_fixture(path;grid=(32,32,1),channels=2)
        R = U.MRDReader
        @test_throws C.Rejected C.noise_basis(read(path),(0,0,0),2)
        for row in f.raw.profiles
            row.head.sample_time_us=2
        end
        noise = ComplexF32[cis(i*j/11) for i in 1:128,j in 1:2]
        h = R.M.AcquisitionHeader(version=1,number_of_samples=128,active_channels=2,
            channel_mask=first(f.raw.profiles).head.channel_mask,sample_time_us=2,
            flags=R.M.ACQ_IS_NOISE_MEASUREMENT)
        push!(f.raw.profiles,R.M.Profile(h,zeros(Float32,0,0),noise))
        for dwell in (2,3)
            h.sample_time_us=dwell
            out = joinpath(dir,"noise$dwell.mrd")
            R.MRIFiles.save(R.MRIFiles.ISMRMRDFile(out),f.raw)
            if dwell==2
                T = C.noise_basis(read(out),(0,0,0),2)
                N = noise .- sum(noise;dims=1)./128
                @test T'*(N'*N/127)*T ≈ [1 0;0 1] atol=1e-5
                maps = C.calibrate(f.source[:,:,1,:],2;W=T)
                @test maps.stats.whitened
                @test reshape(maps.images,:,2) ≈ reshape(f.source,:,2)*T
            else
                @test_throws C.Rejected C.noise_basis(read(out),(0,0,0),2)
            end
        end
    end
    s = U.serve(open_browser=false,check_cuda=false)
    try
        s.controller = :owner
        d = s.demo
        d.state = :ready
        d.file = (;radial=true,channels=4,depth=1)
        @test U.calibration_options(s).block=="radial"
        d.file = (;channels=4,depth=3)
        @test U.calibration_options(s).block=="volume"
        d.file = nothing
        d.coils = (;count=4,imported=false)
        v = cat(U.Coils.rss(images),images;dims=3)
        d.result = U.ViewerResult(v,maximum(abs,v),"test","")
        request(msg,who=:owner) = U.calibration_request(s,who,msg)
        @test first(request("espirit:0:0:2:0",:guest)).state==:idle
        @test first(request("espirit:0:0:2:1")).state==:idle
        @test first(request("espirit:0:0:5:0")).state==:idle
        @test first(request("espirit:0:0:3:0")).state==:running
        wait(s.calibration.task)
        @test s.calibration.state==:ready
        @test d.result.volume===v
        @test isnothing(last(request("calview:0:1:4:map:phase")))
        @test isnothing(last(request("calview:0:1:1:value:phase")))
        for kind in ("map","image","value")
            tile = U.calibration_tile(last(request("calview:0:1:1:$kind:magnitude",:guest)))
            @test length(tile.pixels)==32*32*4
        end
        @test first(request("calclear:0:0")).state==:ready
        U.demo_command!(s,"dismiss:0")
        @test isnothing(s.calibration.result)
    finally
        close(s)
    end
end
