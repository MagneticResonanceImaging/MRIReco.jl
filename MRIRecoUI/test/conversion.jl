@testset "MRIRecoUI M08" begin
    R = MRIRecoUI.SiemensReader
    mktempdir() do dir
        path = joinpath(dir,"PRIVATE_CANARY.dat")
        output = joinpath(dir,"result.mrd")
        plan() = open(R.inspect,path).detail.conversion
        convertfile(hz=nothing) = open(io->R.convertSiemensToMRD(io,R.inspect(io).detail,output,hz),path)
        make(;opts...) = synthetic_raid(path;opts...)
        make(pulseq=true)
        @test plan().block=="trajectory"
        @test_throws R.Rejected convertfile(63860000)
        make(ramp=true)
        @test plan().block=="trajectory"
        make(planar=true,edit_header=x->replace(x,"sKSpace.ucDimension = 2"=>""))
        @test plan().block=="dimension"
        make(edit_header=x->replace(x,"dThickness"=>"removed"))
        @test "slab FOV" in plan().missing_fields
        make(edit_header=x->x*"H1resonanceFrequency_Hz = 11111111\nH1resonanceFrequency_Hz = 22222222\n")
        @test plan().block=="conflict"
        make(partial=true,channels=collect(0:14),edit_header=x->x*"sTXSPEC.asNucleusInfo[0].lFrequency = 63860000\nPatient=PRIVATE_CANARY")
        @test plan().frequency==63860000
        @test "readout factor" in plan().inferred
        @test_throws R.Rejected convertfile(42)
        @test convertfile().source=="protocol"
        original=read(output)
        @test_throws R.Rejected convertfile()
        @test_throws Base.IOError MRIRecoUI.publish_mrd(path,output)
        @test read(output)==original
        @test !occursin("CANARY",String(copy(original)))
        raw=R.RawAcquisitionData(R.MRIFiles.ISMRMRDFile(output))
        @test length(raw.profiles)==3
        @test raw.profiles[2].data==ComplexF32[complex(i+10,c) for i in 1:4,c in 0:14]
        @test raw.params["encodedSize"]==[4,2,2]
        @test raw.params["H1resonanceFrequency_Hz"]==63860000
        rm(output)
        make(planar=true,edit_header=x->replace(x,"sKSpace.lPhaseEncodingLines = 2"=>""))
        @test "phaseencodinglines" in plan().inferred
        @test_throws R.Rejected convertfile()
        @test_throws R.Rejected convertfile(0)
        @test !isfile(output)
        bytes=read(path)
        s=serve(input_root=dir,open_browser=false)
        try
            key=String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                readstate(ws)
                id=only(action(ws,"dat:0:refresh")["dat"]["files"])["id"]
                action(ws,"dat:1:$id")
                wait(s.dat.task)
                for bad in ("save-protocol","save-0","save-1.2","save-4294967296","save-../other")
                    @test action(ws,"dat:2:$bad")["dat"]["revision"]==2
                end
                @test action(ws,"dat:2:save-63860000")["dat"]["state"]=="loading"
                wait(s.dat.task)
                result=action(ws,"status")["dat"]
                @test result["state"]=="ready"
                saved=result["summary"]["saved"]
                @test saved["source"]=="supplied" && saved["reopen"]
                @test occursin(r"^verified-[a-f0-9]{16}\.mrd$",saved["name"])
                @test !occursin("CANARY",JSON.json(result))
                @test action(ws,"dat:3:save-63860000")["dat"]["revision"]==3
                @test length(readdir(dir))==2 && read(path)==bytes
                @test action(ws,"dat:3:reopen")["mrd"]["state"]=="loading"
                wait(s.mrd.task)
                @test action(ws,"status")["mrd"]["summary"]["profiles"]==2
            end
        finally
            close(s)
        end
    end
end
