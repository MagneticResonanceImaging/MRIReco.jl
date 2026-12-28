using Test, MRIRecoUI
isdefined(MRIRecoUI,:Phantom) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","phantom.jl"))
@testset "M18 sampling laboratory" begin
    P=MRIRecoUI.Phantom
    options(f,r=2,n=0,s=42)=P.lab_options([f,string(r),string(n),string(s)])
    for args in (("bad",),("regular",3),("radial",2,51),("random",1,2,-1))
        @test_throws ArgumentError options(args...)
    end
    for factor in (1,2,4,8), family in ("regular","random")
        lines=P.lab_lines(options(family,factor))
        @test length(unique(lines))==128÷factor
        @test 65 in lines
    end
    @test P.lab_lines(options("random"))!=P.lab_lines(options("random",2,0,43))
    run(o)=P.reconstruct_stack(identity,0:0;lab=o)
    clean=run(options("regular",1))
    @test maximum(abs,clean.volume-clean.source)<2e-6
    noisy=run(options("random",4,10))
    @test count(j->any(!iszero,noisy.k[:,j,1]),1:128)==32
    @test noisy.k≈run(options("random",4,10)).k
    @test noisy.k!=run(options("random",4,0)).k
    for family in ("radial","spiral")
        result=run(options(family,1))
        @test size(result.nodes)==(2,24576)
        @test maximum(sum(abs2,result.nodes;dims=1))<=0.250001
        @test size(result.volume)==size(result.source)
        @test all(isfinite,result.volume)
        a,b=abs.(result.source),abs.(result.volume)
        similarity=sum(a.*b)/sqrt(sum(abs2,a)*sum(abs2,b))
        @info "Magnitude similarity" family similarity
        @test similarity>0.90
    end
end

@testset "M18 project and recipe" begin
    U=MRIRecoUI
    args=["random","4","10","42"]
    lab=U.lab_options(args)
    draft=U.project_draft("Phantom","Direct",U.PHANTOM_SHAPE,1,"0.9.2","CPU",NamedTuple[];options=args)
    @test U.freeze_project(draft)["options"]==args
    @test_throws ArgumentError U.lab_options(["spiral","1","5","-1"])
    @test_throws ArgumentError U.lab_options(["spiral","1","5","run()"])
    script=U.julia_recipe("0.9.2";lab)
    @test !occursin("include(",script)
    # The test harness may expose only the UI package. Run with its declared dependencies.
    target=Base.include_string(U,"module LabRecipe end")
    Base.include_string(target,script)
    @test target.volume≈U.Phantom.reconstruct_stack(;lab).volume
end

@testset "M18 fixed slice echo experiment" begin
    U=MRIRecoUI
    args=["regular","1","0","42","10","60","1000","800"]
    lab=U.lab_options(args)
    a=U.Phantom.reconstruct_stack(;lab)
    @test a.volume ≈ a.source
    @test a.volume[:,:,5] ≈ a.volume[:,:,1] .* exp(-40/60) rtol=1e-5
    @test maximum(abs,a.volume) ≈ (1-exp(-1000/800))*exp(-10/60) rtol=1e-5
    @test_throws ArgumentError U.lab_options([args[1:6];"49";"800"])
    @test_throws ArgumentError U.lab_options(args[1:7])
    draft=U.project_draft("Phantom","Direct",U.PHANTOM_SHAPE,1,"0.9.2","CPU",NamedTuple[];options=args)
    @test U.freeze_project(draft)["options"]==args
end
