using Test, MRIRecoUI
include(joinpath(pkgdir(MRIRecoUI),"src","echo_scale.jl"))

@testset "UTE echo order and quantitative gain" begin
    U=MRIRecoUI
    @test U.echo_hint("private_TE30us.dat")== (value=30.,unit="us")
    @test U.echo_hint("a_TE1.25ms.dat")== (value=1.25,unit="ms")
    @test isnothing(U.echo_hint("TE9_TE5.dat"))
    @test isnothing(U.echo_hint("TE1ms_TE2ms.dat"))
    parse_rows(spec;method="RSS",it="3") = U.echo_config([method,"99.9",it,"0.002","2","5",spec],"110")
    config,rows=parse_rows("2/1/30/us,1/2/0.1/ms,3/2/0.001/s")
    @test getproperty.(rows,:te)==[0.03,0.1,1.0]
    @test getproperty.(rows,:number)==[2,1,3]
    for spec in ("1/1/1/ms","1/1/1/ms,1/1/2/ms","1/1/1/ms,2/1/1000/us",
                 "1/1/NaN/ms,2/1/2/ms","1/1/0/ms,2/1/3/ms","1/1/2/ms,2/1/1/ms",
                 "1/1/1/ms,2/1/2/x","1/1/1/ms,2/0/2/ms")
        @test_throws Exception parse_rows(spec)
    end
    @test_throws Exception parse_rows("1/1/1/ms,2/1/3/ms";method="CS-TV",it="1")
    entries="1/1/1/ms,2/1/2/ms,3/1/3/ms"
    for model in ("full","poly-2","bins-1.1.2")
        spec="joint/0.1/1e-5/$model/same-region|"*entries
        @test first(parse_rows(spec;method="CG-SENSE")).joint.model==model
        @test_throws Exception parse_rows(spec)
    end
    for model in ("poly-0","poly-3","bins-1.2.1","bins-1.2","bins-1.3.3","bins-1.2.3","invalid")
        @test_throws Exception U.temporal_spec(model,3)
    end
    for header in ("0/1e-5/full/same-region","0.1/0/full/same-region","0.1/1e-5/poly-2/unconfirmed")
        @test_throws Exception parse_rows("joint/"*header*"|"*entries;method="CG-SENSE")
    end
    x=(;method="cg",white=false,field=nothing,bytes=0)
    opts=(;nx=16,ny=16,nz=4,nc=2,contrasts=[(;i,contrast=i-1,bytes=0,reference=i==1) for i in 1:3])
    v=U.series_settings(x,opts,"confirmed,0/bins-1.1.2,1=3,2=1,3=2")
    @test getproperty.(v.echoes,:i)==[2,3,1]
    @test U.volume_method(nothing,v)=="Joint-CG"
    @test_throws Exception U.series_settings(x,opts,"confirmed,0/poly-3,1=3,2=1,3=2")
    a=ComplexF32[1+im 0; 2im 3]
    images=[a,2a,0.25f0a]
    reference=deepcopy(images)
    scale=echo_scale(images,75)
    @test scale.peak==6 && scale.gain==65535/6
    @test scale.window==4.5
    @test echo_scale(images,100).gain==scale.gain
    @test echo_codes(2a,scale)[2,2]==65535
    @test echo_codes(a,scale)[2,2]==32767
    for image in images
        @test maximum(abs.(echo_codes(image,scale)./scale.gain.-abs.(image)))<=1/scale.gain+1e-7
    end
    @test config.shared
    batch,independent=parse_rows("independent|2/1,1/2")
    @test !batch.shared && all(r->isnothing(r.te),independent)
    @test getproperty.(independent,:number)==[2,1]
    @test_throws Exception parse_rows("independent|2/1,2/1")
    @test_throws Exception parse_rows("independent|1/1/1/ms,2/1/2/ms")
    separate=echo_scale(images,75;shared=false)
    @test separate.peak==[3,6,0.75]
    @test separate.window==[2.25,4.5,0.5625]
    @test separate.gain==65535 ./ separate.peak
    @test all(echo_codes(img,(;peak=p))[2,2]==65535 for (img,p) in zip(images,separate.peak))
    @test_throws Exception echo_scale([a,zero(a)],75;shared=false)
    @test reference==images
    @test_throws Exception echo_scale([zeros(3),zeros(3)],99)
    @test_throws Exception echo_scale([a,a.*NaN],99)
    @test_throws Exception echo_scale([a,zeros(3)],99)
    @test_throws Exception echo_scale([a],99)
end
