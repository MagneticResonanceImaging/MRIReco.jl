using Test
isdefined(Main,:MRIRecoUI) || include("../src/worker_bootstrap.jl")
@testset "R08 project review and clean Julia replay" begin
    U=MRIRecoUI
    e=U.engine_identity()
    draft=U.project_draft("Phantom","Direct",U.PHANTOM_SHAPE,1,"MRIReco "*e.version,"CPU",NamedTuple[])
    r=U.freeze_project(draft)
    @test isempty(U.project_changes(r))
    @test r["version"]==3
    for (k,v) in (("digest","x"),("route","run()"),("presets",["unknown"]),("api",1))
        invalid=deepcopy(r)
        invalid["runtime"][k]=v
        @test_throws Exception U.parse_project(U.JSON.json(invalid))
    end
    changed=deepcopy(r)
    changed["runtime"]["digest"]="0"^64
    @test length(U.project_changes(changed))==1
    @test_throws ArgumentError U.replay_bound!(nothing,changed,[])
    @test U.check_project_engine(changed,true)===true
    @test !isempty(U.project_changes(r,merge(e,(;api=!e.api))))
    legacy=Dict{String,Any}(r)
    delete!(legacy,"runtime")
    legacy["version"]=1
    mktempdir() do dir
        path=joinpath(dir,"MRIReco-project.json")
        script=joinpath(dir,"replay.jl")
        for recipe in (legacy,r)
            document=U.JSON.json(recipe)
            write(path,document)
            write(script,U.project_script(document),"\n@assert size(result)==",repr(U.PHANTOM_SHAPE)," && all(isfinite,result) && maximum(abs,result)>0\n")
            @test success(`$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) $script` |> c->pipeline(c;stdout,stderr))
        end
    end
end
