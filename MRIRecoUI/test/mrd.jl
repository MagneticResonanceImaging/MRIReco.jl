MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","mrd_reader.jl"))
using MRIRecoUI: MRDReader, file_catalog, read_source, device_report
const MF = MRDReader.MRIFiles
const H5 = MRDReader.HDF5

@testset "MRIRecoUI M05" begin
    @testset "MRD round trip and direct reconstruction" begin
        mktempdir() do dir
            source = joinpath(dir,"private-canary.mrd")
            reference = MRDReader.example(source)
            info = MRDReader.inspect(read(source))
            @test info.grid == info.recon == [32,32,1]
            @test info.kind == "cartesian"
            @test info.profiles == 32
            @test info.samples == (32,32)
            @test info.channels == (1,1)
            @test info.signal == 32^2 * sizeof(ComplexF32)
            @test info.working > info.signal
            @test info.nodes == [0]
            raw = MF.RawAcquisitionData(MF.ISMRMRDFile(source))
            actual = MRIRecoUI.Phantom.direct_plane(MF.AcquisitionData(raw))
            @test size(actual) == size(reference)
            @info "MRD direct maximum complex error" maximum(abs,actual-reference)
            @test maximum(abs,actual-reference) < 2e-6
            raw.params["patientName"] = "PRIVATE_CANARY"
            raw.params["receiverChannels"] = 99
            private_file = joinpath(dir,"private.h5")
            MF.save(MF.ISMRMRDFile(private_file),raw)
            safe = MRDReader.inspect(read(private_file))
            @test safe.channels == (1,1)
            @test !occursin("PRIVATE_CANARY",JSON.json(safe))
            raw.profiles[1].head.active_channels = 2
            MF.save(MF.ISMRMRDFile(private_file),raw)
            @test_throws MRDReader.Rejected MRDReader.inspect(read(private_file))
            other = joinpath(dir,"unrelated.hdf5")
            H5.h5open(other,"w") do h
                h["foo"] = [1,2]
            end
            @test_throws MRDReader.Rejected MRDReader.inspect(read(other))
            @test_throws MRDReader.Rejected MRDReader.inspect(UInt8[])
        end
    end
    @testset "Approved roots, changed files and ownership" begin
        @test isempty(file_catalog(nothing))
        @test_throws ArgumentError serve(input_root="",open_browser=false)
        mktempdir() do dir
            root = realpath(mkdir(joinpath(dir,"approved")))
            private = joinpath(root,"subject.mRd")
            MRDReader.example(private)
            cp(private,joinpath(root,"alias.H5"))
            cp(private,joinpath(root,"alias.HDF5"))
            write(joinpath(root,"ignored.dat"),"data")
            write(joinpath(root,".hidden.mrd"),"data")
            mkdir(joinpath(root,"folder.h5"))
            outside = joinpath(dir,"outside.h5")
            cp(private,outside)
            @test isnothing(MRIRecoUI.checked_stamp(root,outside))
            @test isnothing(MRIRecoUI.checked_stamp(root,joinpath(root,"..","outside.h5")))
            catalog = file_catalog(root)
            @test length(catalog) == 3
            @test all(e->length(e.id)==24,catalog)
            @test length(unique(e.id for e in catalog)) == 3
            @test all(e->MRDReader.inspect(read_source(root,e)).profiles==32,catalog)
            source = only(filter(e -> e.path==private,catalog))
            write(private,"changed")
            @test_throws ErrorException read_source(root,source)
            big = joinpath(root,"oversized.mrd")
            open(big,"w") do io
                truncate(io,MRIRecoUI.MRD_LIMIT+1)
            end
            s = serve(input_root=root,open_browser=false)
            try
                key = String(pair(s,pairing_url(s)).body)
                connect_session(s,key) do ws
                    @test readstate(ws)["mrd"]["enabled"]
                    files = action(ws,"mrd:0:refresh")["mrd"]["files"]
                    @test length(files)==4
                    @test !occursin("subject",JSON.json(files))
                    @test !occursin("approved",JSON.json(files))
                    @test action(ws,"mrd:1:../outside.h5")["mrd"]["revision"]==1
                    @test action(ws,"mrd:0:example")["mrd"]["revision"]==1
                    connect_session(s,key) do viewer
                        @test !readstate(viewer)["control"]
                        @test action(viewer,"mrd:1:example")["mrd"]["state"]=="idle"
                    end
                    large = only(filter(f->f["bytes"]>MRIRecoUI.MRD_LIMIT,files))
                    @test action(ws,"mrd:1:"*large["id"])["mrd"]["error"]=="limits"
                    id = files[1]["id"]
                    @test action(ws,"mrd:2:"*id)["mrd"]["state"]=="loading"
                    @test action(ws,"mrd:3:example")["mrd"]["revision"]==3
                    @test action(ws,"demo:0")["demo"]["state"]=="idle"
                    @test action(ws,"mrd:3:clear")["mrd"]["state"]=="idle"
                    @test action(ws,"mrd:4:refresh")["mrd"]["revision"]==5
                    @test action(ws,"mrd:5:"*id)["mrd"]["state"]=="idle"
                end
            finally
                close(s)
            end
        end
    end
    @testset "CUDA discovery is independent of the CPU demo" begin
        @test device_report(["missing"])[1] == :missing
        @test device_report(["unavailable"])[1] == :unavailable
        @test device_report(["failed"])[1] == :failed
        @test device_report(["device Example GPU"]) == (:available,["Example GPU"])
    end
end
