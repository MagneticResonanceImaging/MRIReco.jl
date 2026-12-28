MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","file_plane.jl"))

@testset "MRIRecoUI F01" begin
    R = MRDReader
    B = R.M
    mktempdir() do folder
        path = joinpath(folder,"canary.mrd")
        ref = R.example(path)
        image = MRIRecoUI.file_plane(read(path),(0,0,0),(32,32))
        @test size(image) == (32,32,1)
        @test maximum(abs,image[:,:,1]-ref) < 2e-6
        @test_throws ErrorException MRIRecoUI.file_plane(read(path),(0,1,0),(32,32))
        @test_throws ErrorException MRIRecoUI.file_plane(read(path),(0,0,0),(16,32))

        # Non-square image with asymmetric complex signal, reordered profiles,
        # a distractor group, noise, reversed lines and discarded padding.
        nx,ny = 32,18
        expected = ref[:,8:25]
        fft = R.FFTW
        k = fft.fftshift(fft.fft(fft.ifftshift(expected)))
        raw = MF.RawAcquisitionData(MF.ISMRMRDFile(path))
        raw.params["encodedSize"] = raw.params["reconSize"] = [nx,ny,1]
        resize!(raw.profiles,ny)
        for (y,p) in enumerate(raw.profiles)
            p.head.idx.slice = 2
            p.head.idx.contrast = 4
            p.head.idx.repetition = 7
            p.head.number_of_samples = nx+3
            p.head.discard_pre,p.head.discard_post = 2,1
            p.head.center_sample = iseven(y) ? 17 : 18
            iseven(y) && (p.head.flags = B.ACQ_IS_REVERSE)
            signal = iseven(y) ? reverse(k[:,y]) : k[:,y]
            p.data = reshape(ComplexF32[9;9;signal;9],:,1)
        end
        reverse!(raw.profiles)
        distractor = deepcopy(first(raw.profiles))
        distractor.head.idx.slice = 1
        push!(raw.profiles,distractor)
        noise = deepcopy(distractor)
        noise.head.flags = B.ACQ_IS_NOISE_MEASUREMENT
        push!(raw.profiles,noise)
        MF.save(MF.ISMRMRDFile(path),raw)
        bytes = read(path)
        opts = R.inspect(bytes).preparation.options
        @test opts[1].block == :partial
        @test isnothing(opts[2].block)
        @test_throws ErrorException MRIRecoUI.file_plane(bytes,(1,4,7),(nx,ny))
        actual = MRIRecoUI.file_plane(bytes,(2,4,7),(nx,ny))
        err = maximum(abs,actual[:,:,1]-expected)
        @info "F01 rectangular MRD maximum complex error" err
        @test err < 2e-6
        @test bytes == read(path)
        for (kind,grid,c,reason) in [("radial",[32,32,1],1,:trajectory),
                                     ("cartesian",[32,32,1],2,nothing),
                                     ("cartesian",[32,32,2],1,nothing),
                                     ("cartesian",[1025,32,1],1,:size)]
            @test R.direct_block((;kind,grid),(channels=c,complete=true)) == reason
        end

        s = serve(input_root=folder,open_browser=false)
        try
            key = String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                readstate(ws)
                files = action(ws,"mrd:0:refresh")["mrd"]["files"]
                id = only(files)["id"]
                action(ws,"mrd:1:$id")
                wait(s.mrd.task)
                @test action(ws,"mrd:2:reconstruct")["demo"]["state"] == "idle"
                action(ws,"mrd:2:prepare-1")
                @test action(ws,"mrd:3:reconstruct")["demo"]["state"] == "idle"
                action(ws,"mrd:3:undo")
                action(ws,"mrd:4:prepare-2")
                connect_session(s,key) do other
                    readstate(other)
                    @test action(other,"mrd:5:reconstruct")["demo"]["state"] == "idle"
                end
                @test action(ws,"mrd:5:reconstruct")["demo"]["state"] == "running"
                @test action(ws,"mrd:5:reconstruct")["demo"]["id"] == 1
                wait(s.demo.task)
                ready = action(ws,"status")["demo"]
                @test ready["state"] == "ready"
                @test ready["info"]["shape"] == [nx,ny,1]
                @test ready["info"]["recipe"] == ""
                @test !occursin("canary",JSON.json(ready))
                @test maximum(abs,s.demo.result.volume-actual) < 2e-6
                @test ready["view"] == [1,"magnitude"]
                @test length(ready["pixels"]) == nx*ny*4
                @test action(ws,"view:1:3:phase")["demo"]["view"] == [1,"magnitude"]
                @test action(ws,"view:1:1:phase")["demo"]["view"] == [1,"phase"]
                @test action(ws,"demo:1")["demo"]["state"] == "ready"
                cleared = action(ws,"dismiss:1")
                @test isnothing(cleared["mrd"]["summary"]) && isnothing(s.demo.result)
                @test isnothing(cleared["demo"]["file"])
            end
        finally
            close(s)
        end
    end
end
