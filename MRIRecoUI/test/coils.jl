MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","coils.jl"))
using MRIRecoUI: Coils

@testset "MRIRecoUI M10" begin
    nx,ny = 32,24
    inverse(n) = [cispi(2*x*u/n)/n for x in -n÷2:n÷2-1, u in -n÷2:n÷2-1]
    for c in (1,2,15,21)
        f = Coils.training(nx,ny,c)
        images = Coils.direct(f.acq)
        ref = cat([inverse(nx)*f.k[:,:,j]*transpose(inverse(ny)) for j in 1:c]...; dims=3)
        @test size(images) == (nx,ny,c)
        err = maximum(abs,images-ref)
        relative = sqrt(sum(abs2,images-ref)/sum(abs2,ref))
        @info "Direct coil comparison" c err relative
        @test err < 2e-6
        @test relative < 2e-6
        rss = Coils.rss(images)
        @test maximum(abs,rss-sqrt.(sum(abs2,ref;dims=3))[:,:,1]) < 2e-6
        @test rss ≈ abs.(f.source) atol=2e-6
        @test Coils.rss(reverse(images;dims=3)) ≈ rss
        maps = Coils.estimate(images)
        @test all(isfinite,maps)
        @test all(x->iszero(x) || abs(x-1)<2e-6,Coils.rss(maps))
        @test all(iszero,maps[1,1,:])
        @test Coils.validate_maps(f.truth,1:c,images) === f.truth
    end
    @test_throws ArgumentError Coils.working_bytes(1024,1024,64)
    @test_throws ArgumentError Coils.estimate(zeros(ComplexF32,4,4,2))
    f = Coils.training(nx,ny,2)
    images = Coils.direct(f.acq)
    @test_throws ErrorException Coils.validate_maps(f.truth,[2,1],images)
    @test_throws ErrorException Coils.validate_maps(reverse(f.truth;dims=3),[1,2],images)
    @test_throws ErrorException Coils.validate_maps(f.truth[1:end-1,:,:],[1,2],images)
    @test_throws ErrorException Coils.validate_maps(zero(f.truth),[1,2],images)
    @test_throws ErrorException Coils.validate_maps(f.truth .* NaN32,[1,2],images)

    mktempdir() do root
        path = joinpath(root,"practice.coil.h5")
        dims = MRIRecoUI.COIL_GRID
        truth = Coils.training(dims...).truth
        H5.h5open(path,"w") do h
            h["grid"] = Int32[dims...]
            h["channels"] = Int32.(1:dims[3])
            h["real"] = vec(real.(truth))
            h["imag"] = vec(imag.(truth))
        end
        @test isempty(file_catalog(realpath(root)))
        @test MRDReader.training_maps(read(path),dims).maps == truth
        @test_throws MRDReader.Rejected MRDReader.training_maps(read(path),(32,24,2))
        s = serve(input_root=root,open_browser=false)
        try
            key = String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                readstate(ws)
                @test action(ws,"coils:0")["demo"]["state"] == "running"
                @test action(ws,"dismiss:1")["demo"]["state"] == "idle"
                @test action(ws,"coils:0")["demo"]["state"] == "idle"
                @test action(ws,"calibration:2")["demo"]["state"] == "running"
                wait(s.demo.task)
                result = action(ws,"status")["demo"]
                @test result["state"] == "ready"
                @test result["coils"]["imported"]
                @test result["view"] == [1,"magnitude"]
                @test length(result["pixels"]) == 128^2*4
                @test isnothing(action(ws,"view:3:1:phase")["demo"]["pixels"])
                @test action(ws,"view:3:2:phase")["demo"]["view"] == [2,"phase"]
                @test action(ws,"view:3:25:magnitude")["demo"]["view"] == [25,"magnitude"]
                @test isnothing(action(ws,"view:3:26:magnitude")["demo"]["pixels"])
                @test s.demo.result.volume[:,:,18:25] == truth
                @test action(ws,"dismiss:3")["demo"]["state"] == "idle"
                @test isnothing(s.demo.result) && isnothing(s.demo.coils)
            end
        finally
            close(s)
        end
    end
end
