# Optional end-to-end CSV calibration test with two synthetic radial measurements.
using Test, MRIRecoUI
isdefined(Main,:synthetic_raid) || include("siemens_fixture.jl")
isdefined(Main,:trajectory_fixture) || include("trajectory_fixture.jl")
@testset "F08 imported sensitivity maps and separate field maps" begin
    U=MRIRecoUI
    mktempdir() do root
        sig(p)=string(U.checked_stamp(dirname(p),p))
        inputs=map(1:2) do i
            path=joinpath(realpath(root),"scan$i.dat")
            synthetic_raid(path;planar=true,pulseq=true,channels=[0,18],spatial=Float32[10,20,30,1,0,0,0])
            trajectory_fixture(path;grid=16)
            open(path*".field.csv","w") do io
                println(io,"16,16,X-right,Y-down,Hz,1/s")
                for y in 0:15,x in 0:15
                    println(io,"$x,$y,$(i*10+x),0")
                end
            end
            (;path,signature=sig(path),measurement=1,file=i,te=i,trajectory=sig(path*".1.trajectory.csv"))
        end
        open(inputs[1].path*".sens.csv","w") do io
            println(io,"16,16,X-right,Y-down,0,18")
            for y in 0:15,x in 0:15
                println(io,"$x,$y,0.6,0,0.8,0")
            end
        end
        config=(;method="CS-TV",formats="100",percentile=99.9,shared=true,iterations=2,
            weight=0.002,cg=2,inner=3,mapSpec="maps/csv/each/Hz/1/0/0/registered")
        cmd=U.worker_command(joinpath(pkgdir(U),"src","echo_worker.jl"),["cpu"])
        lines=open(pipeline(cmd;stderr=stderr),"r+") do io
            println(io,U.JSON.json((;inputs,config,stage=root,device="CPU")))
            flush(io)
            readlines(io)
        end
        @test startswith(last(lines),"result ")
        result=U.JSON.parse(last(lines)[8:end])
        @test length(unique(result["mapHashes"]))==3
        @test all(>(0),result["means"])
        @test result["mapSpec"]==config.mapSpec
        meta=read(joinpath(root,"CS-TV","settings.json"),String)
        @test !occursin("scan1.dat",meta)
        @test U.JSON.parse(meta)["mapHashes"]==result["mapHashes"]
    end
end
