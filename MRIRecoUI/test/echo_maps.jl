using Test, MRIRecoUI
@testset "F08 verified echo inputs" begin
    U=MRIRecoUI
    a=(;dims=(2,2),ids=[0,18],t=(;ns=4,dwell=1.7),adc=collect(0:3).*1.7e-6)
    spec="maps/csv/shared/Hz/-1/1.5/0/registered"
    m=U.echo_maps(spec)
    @test U.echo_maps(replace(spec,"Hz"=>"rad/s")).unit=="rad/s"
    csv="2,2,X-right,Y-down,0,18\n"*join(["$x,$y,0.6,0,0.8,0" for y in 0:1 for x in 0:1],"\n")
    sens=U.sensitivity_csv(csv,a)
    @test size(sens)==(2,2,2)
    for bad in (replace(csv,"0,18"=>"18,0"),replace(csv,"0.8"=>"0.7"),csv*"\n0,0",replace(csv,"0.6"=>"NaN"))
        @test_throws Exception U.sensitivity_csv(bad,a)
    end
    raw="2,2,X-right,Y-down,Hz,1/s\n"*join(["$x,$y,12,0" for y in 0:1 for x in 0:1],"\n")
    b=U.echo_field(m,a,raw)
    @test b.adc==a.adc && b.echo==1.5 && b.dwell==1.7
    @test all(z->imag(z)≈-24pi,b.map)
    @test_throws Exception U.echo_field(m,a,replace(raw,"Hz"=>"rad/s"))
    @test_throws Exception U.echo_field(m,a,replace(raw,"2,2"=>"2,3"))
    @test_throws Exception U.echo_field((;m...,echo=4),a,raw)
    @test_throws Exception U.echo_field(m,(;a...,t=(;ns=4,dwell=0)),raw)
    for bad in ("unknown","maps/csv/shared/Hz/0/1/0/registered",replace(spec,"registered"=>"no"))
        @test_throws Exception U.echo_maps(bad)
    end
    fields=["CG-SENSE","99.9","3","0.001","2","5","1/1/1/ms,2/1/2/ms",spec]
    @test first(U.echo_config(fields,"000")).mapSpec==spec
    @test_throws Exception U.echo_config(["RSS";fields[2:end]],"000")
    @test_throws Exception U.echo_config([fields[1:6];"independent|1/1,2/1";spec],"000")
    mktempdir() do dir
        path=joinpath(dir,"fixture.dat")
        hashes=String[]
        @test_throws Exception U.echo_sidecar(path,".sens.csv",2048,hashes)
        write(path*".sens.csv",csv)
        @test U.echo_sidecar(path,".sens.csv",2048,hashes)==csv && length(only(hashes))==64
        @test_throws Exception U.echo_sidecar(path,".sens.csv",1,hashes)
    end
end

@testset "M22 disconnected job and revision safety" begin
    U=MRIRecoUI
    s=U.serve(open_browser=false,check_cuda=false,grace_seconds=0.4)
    try
        lock(s.lock) do
            s.controller=:first
            s.demo.state=:running
            s.disconnected=U.clock()-1
            U.command(s,:first,"release")
            U.command(s,:second,"claim")
            U.command(s,:first,"dismiss:0")
            U.command(s,:second,"dismiss:42")
        end
        sleep(0.9)
        @test isopen(s) && s.demo.state==:running && s.controller===:second
        lock(s.lock) do
            s.demo.state=:idle
        end
        @test timedwait(()->!isopen(s),4)==:ok
    finally
        close(s)
    end
end
