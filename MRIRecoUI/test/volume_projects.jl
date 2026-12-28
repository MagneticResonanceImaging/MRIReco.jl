using Test, MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:OutputWriter,"output_writer"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
isdefined(@__MODULE__,:multichannel_fixture) || include("multichannel_fixture.jl")

@testset "V10 private volume project, staged output and clean replay" begin
    U=MRIRecoUI
    O=U.OutputWriter
    mktempdir() do tmp
        root=realpath(tmp)
        file=joinpath(root,"private-canary.mrd")
        grid=(32,24,6)
        fixture=multichannel_fixture(file;grid,gains=(1f0,0.5f0))
        original=read(file)
        s=U.serve(open_browser=false,check_cuda=get(ENV,"MRIUI_TEST_CUDA","")=="1")
        try
            w=s.workspace
            w.formats="111"
            U.install_selection!(s,U.selected_inputs([file],false))
            m=s.mrd
            wait(m.task)
            @test m.state==:ready
            U.mrd_command!(s,"mrd:$(m.revision):prepare-1")
            w.keep_mrd=true
            w.dicom=(;dx=5.,dy=5.,step=20/6,thickness=20/6,position=[0.,0.,0.],x=[1.,0.,0.],y=[0.,1.,0.],sequence="GR")
            U.mrd_command!(s,"mrd:$(m.revision):reconstruct")
            wait(s.demo.task)
            @test s.demo.state==:ready
            foreach(wait,w.writers)
            @test last(w.saves).state=="saved"
            dir=joinpath(root,last(w.saves).label,"RSS")
            @test read(joinpath(dir,"mrd","acquisition.mrd"))==original
            @test !w.keep_mrd
            @test isfile(joinpath(dir,"dicom.zip"))
            @test length(readdir(joinpath(dir,"dicom")))==6
            @test isfile(joinpath(dir,"volumes","volumes.npz"))
            @test isfile(joinpath(dir,"previews","echo-01","slice-0006.png"))
            a=O.JLD2.load(joinpath(dir,"volumes","volumes.jld2"))
            @test a["coil_images"]≈fixture.source rtol=1e-4
            recipe=U.freeze_project(w.project.draft)
            @test recipe["version"]==3 && recipe["source"]=="MRD"
            @test !occursin("canary",U.JSON.json(recipe))
            @test !occursin(root,U.JSON.json(recipe))
            for (key,value) in (("method","run()"),("version",4),("path","secret"))
                @test_throws Exception U.parse_project(U.JSON.json(merge(recipe,Dict(key=>value))))
            end
            text="cg,2,1,0.01,0,3,0.001,4,5,iterative,8,3;2;0.00001|0.1|0.00001|0~confirmed,0.01,1=4,2=1"
            U.volume_sense!(s,["vol"],["vol",text],U.sense_options(s))
            wait(s.sense.task)
            @test s.sense.state==:ready
            foreach(wait,w.writers)
            @test last(w.saves).state=="saved"
            dir=joinpath(root,last(w.saves).label,"Joint-CG")
            path=joinpath(dir,"recipe","project.json")
            b=U.parse_project(read(path,String))
            script=read(joinpath(dirname(path),"replay.jl"),String)
            @test occursin(bytes2hex(U.SHA.sha256(read(path))),script)
            @test !occursin("canary",script)
            @test occursin("TE-weighted differences",b["runtime"]["route"])
            @test [e["te"] for e in b["solver"]["echoes"]]==[1.,4.]
            @test isfile(joinpath(dir,"maps","sensitivity.npy"))
            @test isfile(joinpath(dir,"previews","echo-02","slice-0006.png"))
            data=O.JLD2.load(joinpath(dir,"volumes","volumes.jld2"))
            @test data["image"]==s.sense.result.image
            @info "V10 original device" s.sense.result.device
            flush(stdout)
            moved=joinpath(root,"relocated.mrd")
            cp(file,moved)
            fresh=U.replay_project(path,[moved];save=true,check_cuda=false)
            @test fresh≈data["image"] rtol=0.001
            @test read(file)==read(moved)==original
            write(moved,"changed")
            @test_throws Exception U.verify_input(first(b["files"]),moved)
        finally
            close(s)
        end
    end
end
