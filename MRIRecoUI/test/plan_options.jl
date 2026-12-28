using Test
isdefined(Main,:MRIRecoUI) || include("../src/worker_bootstrap.jl")
@testset "M20 inspect and validate" begin
    U=MRIRecoUI
    e=U.engine_status()
    @test Set(keys(e.templates))==Set(e.presets)
    if e.api
        @test length(e.templates)==6
        @test occursin("MultiCoilReconstruction",e.templates["multiCoil"])
        @test occursin("LeastSquaresSolverParameter",e.templates["multiCoil"])
        @test occursin("DensityWeightingParameters",e.templates["multiCoil"])
    end
    @test !occursin(pkgdir(U.MRIReco),string(e.templates))
    opt=(;nx=128,ny=128)
    tv=(;cg=4,inner=1)
    controls="1e-5|0.1|1e-5|0"
    for p in ("plan/density/absolute/tv/custom","plan/bad/measurement/tv",
              "plan/density/absolute/eval","plan/density/absolute/l2","plan/density/abs/tv")
        @test_throws Exception U.plan_request(p*"|"*controls,"smooth",tv,opt)
    end
    @test_throws Exception U.plan_request("plan/uniform/absolute/l2|"*controls,"raw",nothing,opt)
    @test U.plan_request(controls,"smooth",nothing,opt).options.penalty=="l2"
    cfg=U.plan_request("plan/uniform/absolute/wavelet|"*controls,"estimated",tv,opt)
    x=(;method="estimated",iterations=4,l2=0.002,tv,nc=U.COIL_GRID[3],white=false,cfg.controls,cfg.field,cfg.options)
    solver=U.solver_recipe!(NamedTuple[],x)
    d=U.project_draft("Coils",U.iterative_label(x),(128,128,1),x.nc,"0.9.2","CPU",NamedTuple[];solver)
    r=U.freeze_project(d)
    @test r["method"]=="CS-Wavelet"
    pnp=merge(x,(;options=U.plan_options("density","absolute","pnp",true,(128,128))))
    draft=U.project_draft("Coils",U.iterative_label(pnp),(128,128,1),x.nc,"0.9.2","CPU",NamedTuple[];
        solver=U.solver_recipe!(NamedTuple[],pnp))
    @test U.freeze_project(draft)["method"]=="PnP"
    @test r["solver"]["options"]["weighting"]=="uniform"
    for (k,v) in (("normalization","other"),("operator","eval"),("penalty","l2"))
        bad=deepcopy(r)
        bad["solver"]["options"][k]=v
        @test_throws Exception U.parse_project(U.JSON.json(bad))
    end
end
