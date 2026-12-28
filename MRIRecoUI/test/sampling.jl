include("trajectory_fixture.jl")
@testset "MRIRecoUI M09" begin
    R = MRIRecoUI.SiemensReader
    mktempdir() do dir
        path = joinpath(dir,"CANARY.dat")
        csv = path*".1.trajectory.csv"
        out = joinpath(dir,"sample.mrd")
        fixture(;kw...) = synthetic_raid(path;planar=true,pulseq=true,kw...)
        info() = open(R.inspect,path).detail
        fixture()
        trajectory_fixture(path)
        text = read(csv,String)
        d = info()
        bindcsv(s=text,detail=d,fields=Dict()) = R.read_trajectory(IOBuffer(s),detail,fields)
        binding = bindcsv()
        t = binding.detail.trajectory
        @test t.variable && t.spokes && t.count==8 && t.source=="nominal"
        @test t.lo≈0.02 atol=1e-7
        @test t.hi≈0.04 atol=1e-7
        @test binding.nodes[:,:,1]==Float32[0 .02 .05 .09;0 0 0 0]
        @test binding.nodes[:,:,2]==Float32[0 0 0 0;0 .02 .05 .09]
        for invalid in (replace(text,"cycles/m"=>"radians"),replace(text,"5,2,0,0"=>"5,3,0,0"),
                        replace(text,"1,2,2,0"=>"1,3,2,0"),replace(text,"1,2,2,0"=>"1,2,NaN,0"),
                        replace(text,"cycles/m"=>"cycles/pixel"),replace(text,"1,2,2,0"=>"1,2,2,1"),
                        replace(text,"1,2,2,0"=>"1,2,7,0"),text*"1,1,0,0\n",split(text,"2,4,")[1])
            @test_throws R.Rejected bindcsv(invalid)
        end
        @test_throws R.Rejected bindcsv(text,(; d...,grouped=true))
        @test_throws R.Rejected bindcsv(text,(; d...,reversed=1))
        @test_throws R.Rejected bindcsv(text,(; d...,unsupported=true))
        @test_throws R.Rejected open(io->R.convertSiemensToMRD(io,binding.detail,out,63860000),path)
        open(io->R.convertSiemensToMRD(io,binding.detail,out,63860000;nodes=binding.nodes),path)
        raw=R.RawAcquisitionData(R.MRIFiles.ISMRMRDFile(out))
        @test all(raw.profiles[j].traj==binding.nodes[:,:,j] for j in 1:2)
        @test raw.profiles[2].data==ComplexF32[complex(i+10,c) for i in 1:4,c in 1:2]
        @test raw.profiles[2].head.sample_time_us==2
        m=MRDReader.inspect(read(out))
        @test m.kind=="other" && m.normalized && m.nodes==[2]
        @test m.trajectory.source=="embedded" && m.trajectory.preview==t.preview
        @test m.trajectory.lo==t.lo && m.trajectory.hi==t.hi
        @test first(m.preparation.options).block==:trajectory
        fixture(ramp=true)
        trajectory_fixture(path;ramp=true)
        ramp=read(csv,String)
        fields=open(path) do io
            R.siemens_header(io,only(R.raid_entries(io))).fields
        end
        a=bindcsv(ramp,info(),fields)
        radii = Float32[.0025,.02,.04,.0575]
        @test a.nodes[:,:,1]≈[radii';zeros(1,4)]
        @test a.nodes[:,:,2]≈[zeros(1,4);radii']
        @test_throws R.Rejected bindcsv(ramp,d,Dict())
        @test_throws R.Rejected bindcsv(ramp,d,merge(fields,Dict("alRegridDelaySamplesTime"=>1.0)))
        @test_throws R.Rejected bindcsv(replace(ramp,"1000000"=>"0"),d,fields)
        @test_throws R.Rejected bindcsv(replace(ramp,"angle_rad"=>"angle_deg"),d,fields)
        @test_throws R.Rejected bindcsv(first(split(ramp,"2,1.57")),d,fields)
        fixture()
        trajectory_fixture(path)
        s=serve(input_root=dir,open_browser=false)
        try
            key=String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                readstate(ws)
                id=only(action(ws,"dat:0:refresh")["dat"]["files"])["id"]
                action(ws,"dat:1:$id")
                wait(s.dat.task)
                @test action(ws,"dat:2:save-63860000")["dat"]["revision"]==2
                @test action(ws,"dat:2:attach")["dat"]["state"]=="loading"
                wait(s.dat.task)
                result=action(ws,"status")["dat"]
                @test result["summary"]["detail"]["trajectory"]["count"]==8
                @test !occursin("CANARY",JSON.json(result))
                write(csv,"changed")
                action(ws,"dat:3:save-63860000")
                wait(s.dat.task)
                @test action(ws,"status")["dat"]["error"]=="changed"
                @test length(file_catalog(realpath(dir)))==1
            end
        finally
            close(s)
        end
    end
end
