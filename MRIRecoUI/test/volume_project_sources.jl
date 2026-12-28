using Test,MRIRecoUI
isdefined(@__MODULE__,:synthetic_raid) || include("siemens_fixture.jl")
@testset "V10 Siemens group replay and project sources" begin
    U=MRIRecoUI
    mktempdir() do tmp
        dir=realpath(tmp)
        path=joinpath(dir,"private.dat")
        synthetic_raid(path;echoes=2)
        s=U.serve(open_browser=false,check_cuda=false)
        try
            w=s.workspace
            w.formats="000"
            U.install_selection!(s,U.selected_inputs([path],false))
            m=s.dat
            wait(m.task)
            U.dat_command!(s,"dat:$(m.revision):group-2")
            wait(m.task)
            @test m.state==:ready
            U.dat_command!(s,"dat:$(m.revision):volume-direct")
            wait(s.demo.task)
            @test s.demo.state==:ready
            @test isempty(w.saves)
            recipe=U.freeze_project(w.project.draft)
            @test recipe["volume"]["selection"]==2
            @test recipe["group"][2]==1
            @test length(recipe["files"])==1
            json=joinpath(dir,"project.json")
            legacy=Dict{String,Any}(recipe)
            delete!(legacy,"runtime")
            legacy["version"]=2
            for record in (recipe,legacy)
                write(json,U.JSON.json(record))
                @test U.replay_project(json,[path];check_cuda=false)≈s.demo.result.volume
            end
        finally
            close(s)
        end
    end
end
