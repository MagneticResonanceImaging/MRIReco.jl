using Test,MRIRecoUI
isdefined(MRIRecoUI,:OutputWriter) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","output_writer.jl"))

@testset "V10 spatial export gates and guided recipes" begin
    U=MRIRecoUI
    O=U.OutputWriter
    grid=(8,8,4)
    arr=ones(ComplexF32,grid)
    recipe=Dict("grid"=>collect(grid),"channels"=>1,"solver"=>nothing,"method"=>"Direct",
        "volume"=>Dict("fov"=>[80.,80.,20.]))
    for step in (0.,2.,-5.)
        mktempdir() do stage
            g=Dict{String,Any}("step"=>step,"thickness"=>5.,"dx"=>10.,"dy"=>10.,"position"=>[0.,0.,0.],
                "x"=>[1.,0.,0.],"y"=>[0.,1.,0.],"sequence"=>"GR")
            meta=Dict{String,Any}("dicom"=>g)
            if step == -5
                O.store_volume(stage,"000",meta,arr,nothing,recipe)
                @test length(readdir(joinpath(stage,"Direct","dicom")))==4
                @test meta["dicom_export"].count==4
            else
                @test_throws Exception O.store_volume(stage,"000",meta,arr,nothing,recipe)
                @test !isfile(joinpath(stage,"Direct","settings.json"))
            end
        end
    end
    for f in ((;radial3d=true,mode="full",profiles=1024),(;spiral3d=true,mode="cones",arms=4,noise=0,seed=1))
        file=(;f...,example=true,dims=(64,64),depth=64,channels=4,fov=(140.,140.,140.))
        s=(;demo=(;file,result=(;versions="MRIReco 0.9.2")),workspace=nothing,mrd=nothing)
        r=U.freeze_project(U.volume_draft(s,nothing,"CPU"))
        @test isempty(r["files"]) && r["source"]=="Practice" && r["version"]==3
        @test r["options"]==U.volume_arguments(file)
        r["volume"]["unit"]="cycles/m"
        @test_throws Exception U.parse_project(U.JSON.json(r))
    end
    @test isnothing(U.project_options(String.(split("xyz spc 32 256 2 64 64 140 140 140 2 63860000 1 cycles/m dsp xyz+++ nodes 64"));volume=true))
end
