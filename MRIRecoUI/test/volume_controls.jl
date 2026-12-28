using Test, MRIRecoUI

@testset "V08 volume controls and field registration" begin
    U=MRIRecoUI
    f=(;dims=(8,8),depth=8,channels=4,dwell=2.0,example=true,spiral3d=true,samples=32)
    opt=U.volume_options((;mrd=nothing),f)
    @test opt.limit==4 && !opt.noise && !opt.cart
    base="tv,2,3,0.01,0,4,0.002,4,5,iterative,8,3;2;0.00001|0.1|0.00001|0"
    x,empty=U.volume_settings(base,opt)
    @test x.rank==2 && x.method=="tv" && isnothing(empty)
    for bad in ("tv,5,3","tv,1,3","xx,2,3","tv,2,9")
        @test_throws Exception U.volume_settings(replace(base,"tv,2,3"=>bad),opt)
    end
    @test_throws Exception U.volume_settings(replace(base,"iterative"=>"geometry"),opt)
    @test_throws Exception U.volume_settings(replace(base,"0.01,0"=>"0.01,1"),opt)
    uniform=base*"|uniform|Hz|-1|8.5|registered|2|20,0"
    settings,map=U.volume_settings(uniform,opt)
    @test size(map)==(8,8,8) && all(==(ComplexF32(0,-80pi)),map)
    @test settings.field.echo==8.5
    @test first(U.volume_settings(replace(uniform,";2;"=>";2,1e-5;"),opt)).accuracy==1e-5
    @test_throws Exception U.volume_settings(replace(uniform,";2;"=>";2,0.4;"),opt)
    @test_throws Exception U.volume_settings(uniform,(;opt...,dwell=0.0))
    @test_throws Exception U.volume_settings(replace(uniform,"registered"=>"unverified"),opt)
    csv=base*"|csv|rad/s|1|0|registered|1|8,8,8,XYZ,rad/s,1/s\n"*
        join(("$i,$j,$k,$(i+10j+100k),0" for k in 0:7 for j in 0:7 for i in 0:7),"\n")
    _,map=U.volume_settings(csv,opt)
    @test map[3,4,5]==432im
    @test_throws Exception U.volume_settings(replace(csv,"8,8,8,XYZ"=>"8,8,9,XYZ"),opt)
    @test_throws Exception U.volume_settings(replace(csv,"0,0,0,0,0"=>"0,0,1,0,0"),opt)
    @test_throws Exception U.volume_settings(csv,(;opt...,dwell=999.0))
    large=U.volume_options((;mrd=nothing),(;dims=(448,224),depth=102,channels=15,example=false,
        siemens3d=true,family="cartesian"))
    @test 2<=large.limit<15
end
@testset "V09 TE confirmation and memory bounds" begin
    U=MRIRecoUI
    choices=[(;i,contrast=i-1,reference=i==1,bytes=0) for i in 1:3]
    f=(;dims=(8,8),depth=8,channels=2,example=true)
    opt=(;U.volume_options((;mrd=nothing),f)...,contrasts=choices)
    base="cg,2,1,0,0,4,0.001,4,5,iterative,8,3;2;0.00001|0.1|0.00001|0"
    @test !haskey(first(U.volume_settings(base,opt)),:echoes)
    x=first(U.volume_settings(base*"~confirmed,0.01,1=4,2=1",opt))
    @test [e.i for e in x.echoes]==[2,1]
    @test x.beta==0.01f0
    mktempdir() do tmp
        path=joinpath(realpath(tmp),"original.mrd")
        write(path,"fixture")
        entry=(;id=1,path,stamp=U.stamp(stat(path)))
        f=(;dims=(8,8),depth=8,channels=2,example=false,key=(0,0,0),fov=(80.,80.,40.))
        s=(;demo=(;file=f,result=(;versions="MRIReco 0.9.2")),workspace=(;stage=nothing),
            mrd=(;entries=[entry],selected=1,root=dirname(path)))
        cfg=first(U.volume_settings(base*"~confirmed,0/poly-1,1=4,2=1",opt))
        doc=U.freeze_project(U.volume_draft(s,cfg,"CPU"))
        @test doc["method"]=="Joint-CG"
        @test doc["solver"]["model"]=="poly-1"
        @test doc["solver"]["echoes"][1]["i"]==2
        doc["solver"]["model"]="poly-2"
        @test_throws Exception U.parse_project(U.JSON.json(doc))
    end
    for bad in ("confirmed,0,1=1","confirmed,0,1=2,1=4","confirmed,0,1=2,2=2","confirmed,0,1=NaN,2=1",
                "confirmed,0,1=-1,2=1","confirmed,0,1=1e-9,2=2","confirmed,0,2=1,3=2","confirmed,2,1=1,2=2","missing,0,1=1,2=2")
        @test_throws Exception U.volume_settings(base*"~"*bad,opt)
    end
    @test_throws Exception U.volume_settings(base*"~confirmed,0,1=1,2=2",(;opt...,nx=10^7))
end

@testset "Full receivers under the Cartesian working budget" begin
    U=MRIRecoUI
    f=(;dims=(448,224),depth=102,channels=15,dwell=0.0,example=false,siemens3d=true,family="cartesian",samples=352)
    opt=U.volume_options((;mrd=nothing),f)
    @test opt.stream && opt.limit==3
    base="tv,15,4,0.01,0,6,0.002,5,10,iterative,8,3;2;0.00001|0.1|0.00001|0"
    for method in ("cg","tv")
        x,_=U.volume_settings(replace(base,"tv"=>method),opt)
        @test x.stream && x.rank==15 && x.bytes<=5*1024^3
    end
    @test !first(U.volume_settings(replace(base,",15,"=>",3,"),opt)).stream
    @test_throws ErrorException U.volume_settings(replace(base,"tv,15"=>"rss,15"),opt)
    @test_throws ErrorException U.volume_settings(replace(base,",15,"=>",14,"),opt)
    @test_throws ErrorException U.volume_settings(base,(;opt...,stream=false))
    @test_throws ErrorException U.volume_settings(base*"~confirmed,0,1=1,2=2",opt)
end
