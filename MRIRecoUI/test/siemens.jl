MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","siemens_reader.jl"))
include("siemens_fixture.jl")
@testset "MRIRecoUI M07" begin
    R = MRIRecoUI.SiemensReader
    mktempdir() do dir
        root = realpath(dir)
        path = joinpath(root,"PRIVATE_CANARY.DaT")
        inspect(n=0) = open(io->R.inspect(io,n),path)
        fixture(;kwargs...) = synthetic_raid(path;kwargs...)
        fixture(measurements=2,planar=true,channels=[2,5,8],edit_header=x->x*"Patient=PRIVATE_CANARY")
        bytes = read(path)
        list = inspect()
        @test length(list.measurements)==2
        @test isnothing(list.detail)
        @test_throws R.Rejected inspect(3)
        gre = inspect(2).detail
        @test gre.number==2 && gre.channels==3
        @test gre.ids==[2,5,8]
        @test gre.grid.encoded==(4,2,1) && gre.grid.base==(2,2,1)
        @test gre.coverage.complete && gre.coverage.samples==8
        @test gre.dwell==2 && gre.centers==(2,2)
        @test first(list.measurements).sync==1 && first(list.measurements).auxiliary==2
        @test !occursin("CANARY",JSON.json(inspect(2)))
        @test read(path)==bytes
        fixture(partial=true,channels=collect(0:14),reverse=true)
        t1 = inspect().detail
        @test t1.grid.encoded==(4,2,2)
        @test !t1.coverage.complete && t1.coverage.acquired==3 && t1.coverage.expected==4
        @test t1.channels==15 && t1.reversed==3
        fixture(planar=true,edit_header=x->replace(x,"sKSpace.ucDimension = 2"=>""))
        uncertain = inspect().detail
        @test uncertain.ambiguous && isnothing(uncertain.coverage)
        fixture(pulseq=true,channels=collect(0:20))
        ute = inspect().detail
        @test ute.sampling==:pulseq && ute.channels==21
        @test isnothing(ute.grid) && isnothing(ute.coverage)
        fixture(ramp=true)
        @test inspect().detail.sampling==:regrid
        fixture(edit_header=x->replace(x,"lBaseResolution"=>"unknown"))
        @test inspect().detail.sampling==:unknown
        for opts in ((;changed=true),(;duplicate=true),(;packed=true),(;missing_end=true),(;badlength=true))
            fixture(;opts...)
            @test_throws Union{R.Rejected,ArgumentError} inspect()
        end
        write(path,"not a VD/VE file")
        @test_throws ArgumentError inspect()
        write(path,bytes)
        @test isempty(file_catalog(root))
        @test length(file_catalog(root,(".dat",)))==1
        s = serve(input_root=root,open_browser=false)
        try
            key=String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                readstate(ws)
                files = action(ws,"dat:0:refresh")["dat"]["files"]
                id = only(files)["id"]
                @test !occursin("CANARY",JSON.json(files))
                @test action(ws,"dat:1:../PRIVATE_CANARY.DaT")["dat"]["state"]=="idle"
                connect_session(s,key) do second
                    readstate(second)
                    @test action(second,"dat:1:$id")["dat"]["state"]=="idle"
                end
                @test action(ws,"dat:1:$id")["dat"]["state"]=="loading"
                @test action(ws,"demo:0")["demo"]["state"]=="idle"
                @test action(ws,"mrd:0:refresh")["mrd"]["revision"]==0
                @test action(ws,"dat:2:clear")["dat"]["state"]=="idle"
                action(ws,"dat:3:$id")
                wait(s.dat.task)
                result = action(ws,"status")["dat"]
                @test result["state"]=="ready" && isnothing(result["summary"]["detail"])
                @test action(ws,"dat:4:select-5")["dat"]["revision"]==4
                @test action(ws,"dat:4:select-2")["dat"]["state"]=="loading"
                wait(s.dat.task)
                full = action(ws,"status")
                @test !occursin("PRIVATE_CANARY",JSON.json(full))
                @test full["dat"]["summary"]["detail"]["ids"]==[2,5,8]
                @test full["dat"]["summary"]["detail"]["number"]==2
                @test action(ws,"dat:4:clear")["dat"]["state"]=="ready"
                @test read(path)==bytes
                write(path,"replaced")
                action(ws,"dat:5:select-1")
                wait(s.dat.task)
                @test action(ws,"status")["dat"]["error"]=="changed"
                @test isnothing(action(ws,"dat:6:clear")["dat"]["summary"])
            end
        finally
            close(s)
        end
    end
end
