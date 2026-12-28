using Test, MRIRecoUI
isdefined(MRIRecoUI,:MRDReader) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","mrd_reader.jl"))

@testset "M17 private project replay" begin
    U=MRIRecoUI
    mktempdir() do dir
        original=joinpath(realpath(dir),"private-canary.mrd")
        expected=U.MRDReader.example(original)
        slots=[(;role="signal",path=original,stamp=string(U.stamp(stat(original))))]
        draft=U.project_draft("MRD","Direct",(32,32,1),1,"MRIReco 0.9.2","CPU",slots;group=[0,0,0])
        recipe=U.freeze_project(draft)
        text=U.JSON.json(recipe)
        @test !occursin("private-canary",text)
        @test !occursin(dir,text)
        @test recipe["files"][1]["alias"]=="input1"
        for (key,value) in (("version",2),("path","/private"),("method","run()"),
                            ("patient","PRIVATE"),("pixels",[1,2]),("grid",[0,32,1]))
            @test_throws Exception U.parse_project(U.JSON.json(merge(recipe,Dict(key=>value))))
        end
        @test_throws Exception U.parse_project("["^100)
        @test_throws Exception U.parse_project(" "^U.PROJECT_LIMIT*"{}")
        project=joinpath(dir,"recipe.json")
        write(project,text)
        relocated=joinpath(mkdir(joinpath(dir,"new")),"signal.MRD")
        cp(original,relocated)
        @test_throws Exception U.replay_project(project,[];check_cuda=false)
        open(relocated,"r+") do io
            byte=read(io,UInt8)
            seekstart(io)
            write(io,~byte)
        end
        @test_throws Exception U.verify_input(recipe["files"][1],relocated)
        cp(original,relocated;force=true)
        result=U.replay_project(project,[relocated];save=true,check_cuda=false)
        @test size(result)==(32,32,1)
        @test maximum(abs,result[:,:,1]-expected)<2e-6
        @test read(original)==read(relocated)
        @test any(endswith(file,".jld2") for (_,_,files) in walkdir(dir) for file in files)
    end
end

@testset "M17 ordered echoes and shared trajectory" begin
    U=MRIRecoUI
    mktempdir() do folder
        slots=NamedTuple[]
        for (role,name) in [("signal","a.dat"),("signal","b.dat"),("trajectory","shared.csv")]
            path=joinpath(realpath(folder),name)
            write(path,name)
            U.project_slot!(slots,role,path,string(U.stamp(stat(path))))
        end
        rows=[(;signal=i,measurement=1,te=0.1i,trajectory=3,options=String[]) for i in 1:2]
        batch=(;percentile=99,iterations=4,weight=0.01,cg=2,inner=2,registration=nothing)
        d=U.project_draft("Echoes","RSS",(16,16,1),2,"0.9.2","CPU",slots;rows,batch,gain=0.25)
        r=U.freeze_project(d)
        @test U.project_batch(r).shared
        joint=(;beta=0.0,tol=1e-5,model="bins-1.1")
        jd=U.project_draft("Echoes","CG-SENSE",(16,16,1),2,"0.9.2","CPU",slots;
            rows,batch=(;batch...,shared=true,joint),gain=0.25)
        jr=U.freeze_project(jd)
        @test U.project_batch(U.parse_project(U.JSON.json(jr))).joint==joint
        spec="maps/csv/each/Hz/-1/0/0/registered"
        md=U.project_draft("Echoes","CG-SENSE",(16,16,1),2,"0.9.2","CPU",slots;
            rows,batch=(;batch...,shared=true,joint,mapSpec=spec,mapHashes=["a"^64,"b"^64,"c"^64]),
            gain=0.25,route="Field-corrected MRIReco operators / Temporal subspace")
        mapped=U.freeze_project(md)
        @test U.project_batch(mapped).mapSpec==spec
        mapped["batch"]["mapHashes"][1]="invalid"
        @test_throws Exception U.parse_project(U.JSON.json(mapped))
        jr["batch"]["joint"]["model"]="bins-2.1"
        @test_throws Exception U.parse_project(U.JSON.json(jr))
        batch_rows=[(;x...,te=nothing) for x in rows]
        b=U.project_draft("Echoes","RSS",(16,16,1),2,"0.9.2","CPU",slots;
            rows=batch_rows,batch=(;batch...,shared=false),gain=[2.,3.])
        recipe=U.freeze_project(b)
        @test !U.project_batch(U.parse_project(U.JSON.json(recipe))).shared
        recipe["gain"]=[1.]
        @test_throws Exception U.parse_project(U.JSON.json(recipe))
        @test r["gain"]==0.25
        @test [x["te"] for x in r["rows"]]==[0.1,0.2]
        @test length(r["files"])==3
        r["rows"][2]["te"]=0.05
        @test_throws Exception U.parse_project(U.JSON.json(r))
        r["rows"][2]["te"]=0.2
        r["rows"][2]["signal"]=1
        @test_throws Exception U.parse_project(U.JSON.json(r))
    end
end
