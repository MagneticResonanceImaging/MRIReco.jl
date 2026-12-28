using Test, MRIRecoUI
include(joinpath(pkgdir(MRIRecoUI),"src","echo_registration.jl"))

@testset "Opt-in UTE registration" begin
    R=EchoRegistration
    fields=["RSS","99.9","3","0.002","2","4","1/1/30/us,2/1/100/us"]
    config(opt...)=first(MRIRecoUI.echo_config([fields;collect(opt)],"110"))
    @test isnothing(config().registration)
    settings="same-region/CS-TV/6/1e-5/0.5/500/3/2/4/0.002"
    @test config(settings).registration.limit==6
    for bad in ("",replace(settings,"same-region"=>"no"),replace(settings,"/6/"=>"/NaN/"),
                replace(settings,"/0.5/"=>"/1.1/"),replace(settings,"/500/"=>"/0/"))
        @test_throws Exception config(bad)
    end
    phantom(x,y)=exp(-((x-19)^2+(y-27)^2)/42)+0.6exp(-((x-39)^2+(y-16)^2)/22)
    fixed=[phantom(x,y) for x=1:64,y=1:48]
    a,b=1.25,-0.75
    moving=[0.4phantom(x-a,y-b) for x=1:64,y=1:48]
    shift=R.estimate(fixed,moving)
    @test shift.dx ≈ -a atol=0.02
    @test shift.dy ≈ -b atol=0.02
    @test R.correlation(fixed,moving)<R.correlation(fixed,fixed)
    @test_throws R.Unreliable R.estimate(fixed,moving;limit=0.1)
    @test_throws R.Unreliable R.estimate(fixed,moving;iterations=1)
    @test_throws R.Unreliable R.estimate(fixed,zero(moving))
    @test_throws R.Unreliable R.estimate(fixed,ones(48,64))
    k=Float32[0 0.125 -0.3 0.25; 0 -0.25 0.125 0.25]
    raw=ComplexF32[i+im*j for i in 1:4,j in 1:3]
    moved=raw .* cispi.(-2f0.*(a.*k[1,:].+b.*k[2,:]))
    original=copy(moved)
    aligned=R.translate(moved,k,(;dx=-a,dy=-b))
    @test aligned ≈ raw rtol=1e-6
    @test abs.(aligned) ≈ abs.(moved) rtol=1e-6
    @test moved==original
    @test R.translate(raw,k,(;dx=0.,dy=0.))==raw
end
