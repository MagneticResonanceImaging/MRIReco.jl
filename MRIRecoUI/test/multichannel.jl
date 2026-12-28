include("multichannel_fixture.jl")

@testset "MRIRecoUI F02" begin
    R = MRDReader
    @test R.direct_block((kind="cartesian",grid=[512,512,64]),(channels=15,complete=true)) == :budget
    @test R.direct_block((kind="cartesian",grid=[32,32,1]),(channels=65,complete=true)) == :channels
    @test R.direct_block((kind="cartesian",grid=[32,32,1]),(channels=2,complete=true);
                         working=R.MAX_WORK) == :budget
    mktempdir() do dir
        path = joinpath(dir,"private.mrd")
        for (nz,c) in ((1,2),(1,15),(1,21),(4,1),(5,2))
            grid = (32,24,nz)
            f = multichannel_fixture(path; grid,channels=c)
            bytes = read(path)
            option = only(R.inspect(bytes).preparation.options)
            @test isnothing(option.block)
            @test option.preview.channels == c
            @test option.preview.reversed == 12nz
            @test option.preview.trimmed == 72nz
            @test option.preview.centers == (16,16)
            @test_throws ErrorException MRIRecoUI.file_plane(bytes,(0,0,0),grid;channels=c+1)
            result = MRIRecoUI.file_plane(bytes,(0,0,0),grid;channels=c)
            @test read(path)==bytes
            @test size(result)==(32,24,nz*(c>1 ? c+1 : 1))
            images = reshape(result,grid...,:)
            coils = c>1 ? images[:,:,:,2:end] : images
            err = maximum(abs,coils-f.source)
            @test err < 2e-6
            if c>1
                ref = sqrt.(sum(abs2,ComplexF64.(f.source);dims=4))
                rms = maximum(abs,images[:,:,:,1]-ref[:,:,:,1])
                @info "F02 Cartesian reference" nz c err rms
                @test rms < 2e-6
                @test all(isreal,images[:,:,:,1])
            end
        end
        bytes = read(path)
        raw = MF.RawAcquisitionData(MF.ISMRMRDFile(path))
        h = first(raw.profiles).head
        original = h.channel_mask
        h.channel_mask = ntuple(i->UInt64(i==1),16)
        @test only(R.profile_plans(raw.profiles,(kind="cartesian",grid=[32,24,5])).report.options).problem == :mask
        h.channel_mask = ntuple(i->UInt64(i==1 ? 6 : 0),16)
        @test only(R.profile_plans(raw.profiles,(kind="cartesian",grid=[32,24,5])).report.options).problem == :mixed
        h.channel_mask = original
        pop!(raw.profiles)
        MF.save(MF.ISMRMRDFile(path),raw)
        @test only(R.inspect(read(path)).preparation.options).block == :partial
        @test_throws ErrorException MRIRecoUI.file_plane(read(path),(0,0,0),(32,24,5);channels=2)
        write(path,bytes)
        s = serve(input_root=dir,open_browser=false)
        try
            key = String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                readstate(ws)
                id = only(action(ws,"mrd:0:refresh")["mrd"]["files"])["id"]
                action(ws,"mrd:1:$id")
                wait(s.mrd.task)
                action(ws,"mrd:2:prepare-1")
                @test action(ws,"mrd:3:reconstruct")["demo"]["state"]=="running"
                wait(s.demo.task)
                result = action(ws,"status")["demo"]
                @test result["state"] == "ready"
                @test result["view"] == [3,"magnitude"]
                @test result["coils"]["count"] == 2
                @test length(result["pixels"])==32*24*4
                @test !occursin("private",JSON.json(result))
                @test action(ws,"view:1:5:phase")["demo"]["view"] == [3,"magnitude"]
                @test action(ws,"view:1:15:phase")["demo"]["view"] == [15,"phase"]
                @test isnothing(action(ws,"view:1:16:magnitude")["demo"]["pixels"])
                @test action(ws,"dismiss:1")["demo"]["state"]=="idle"
                @test isnothing(s.demo.result) && isnothing(s.demo.file)
            end
        finally
            close(s)
        end
    end
end
