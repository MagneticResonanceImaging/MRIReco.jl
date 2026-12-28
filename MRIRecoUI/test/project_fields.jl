using Test, MRIRecoUI
@testset "R08 shared field controls and private handoff" begin
    U=MRIRecoUI
    mktempdir() do dir
        path=joinpath(dir,"private.csv")
        for nz in (1,2), source in ("uniform","csv")
            opt=(;nx=1,ny=1,nz,samples=10,dwell=2.)
            raw=source=="uniform" ? "10,2" : nz==1 ? "1,1,X-right,Y-down,Hz,1/s\n0,0,10,2" :
                "1,1,2,XYZ,Hz,1/s\n0,0,0,10,2\n0,0,1,20,3"
            write(path,raw*"\n")
            c=U.field_config("1e-5|0.1|1e-5|0|$source|Hz|-1|2|registered|0.5|$raw",opt)
            slots=NamedTuple[]
            field=U.project_field!(slots,c.field)
            @test length(slots)==Int(source=="csv")
            x=nz==1 ? (;field,c.controls) : (;field,c.controls...)
            settings=U.JSON.parse(U.JSON.json(x))
            text=U.replay_controls(settings,[(;path)])
            @test U.field_config(text,opt).map==c.map
            @test !occursin("private",U.JSON.json(settings))
        end
    end
    p=U.ProjectSession()
    p.recipe=U.freeze_project(U.project_draft("Phantom","Direct",U.PHANTOM_SHAPE,1,
        "MRIReco "*U.engine_identity().version,"CPU",NamedTuple[]))
    idle=(;state=:idle)
    s=(;demo=idle,dat=idle,mrd=idle,sense=idle,calibration=idle,workspace=(;project=p,writers=Task[],state=:idle))
    bundle=U.project_snapshot(s,true).handoff
    @test occursin(bytes2hex(U.SHA.sha256(bundle.document)),bundle.script)
    @test isnothing(U.project_snapshot(s,false).handoff)
    U.project_command!(s,"project:0:reset")
    @test isnothing(U.project_snapshot(s,true).handoff)
end
