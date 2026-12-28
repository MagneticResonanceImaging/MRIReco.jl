using Test, MRIRecoUI
for (sym,name) in ((:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",name*".jl"))
end
isdefined(Main,:synthetic_raid) || include("siemens_fixture.jl")

@testset "Detected patient geometry" begin
    S,R,D=MRIRecoUI.SiemensReader,MRIRecoUI.MRDReader,MRIRecoUI.DerivedDICOM
    json(x)=MRIRecoUI.JSON.parse(MRIRecoUI.JSON.json(x))
    mktempdir() do dir
        input=joinpath(dir,"fixture.dat")
        out=joinpath(dir,"fixture.mrd")
        for q in (zeros(Float32,7),Float32[1,2,3,2,0,0,0])
            synthetic_raid(input;planar=true,spatial=q)
            @test isnothing(open(S.inspect,input).detail.pose)
        end
        synthetic_raid(input;planar=true,spatial=Float32[10,20,30,1,0,0,0])
        d=open(S.inspect,input).detail
        @test d.pose.x==(0,1,0) && d.pose.y==(1,0,0)
        @test d.extent==(40,20,10)
        open(io->S.convertSiemensToMRD(io,d,out,63860000),input)
        m=R.inspect(read(out))
        pose=only(m.preparation.options).preview.pose
        @test pose==d.pose
        g=D.suggest(m.grid,m.fov,json(pose))
        @test g.position≈[5,-10,30]
        @test g.dx==20 && g.dy==10 && g.thickness==10 && isnothing(g.step)
        volume=D.suggest([4,2,3],[80,20,12],json(pose))
        @test volume.step==-4 && volume.position≈[5,-10,26]
        @test isnothing(D.suggest(m.grid,m.fov,nothing).position)
        rows=R.MRIFiles.RawAcquisitionData(R.MRIFiles.ISMRMRDFile(out)).profiles
        rows[2].head.position=(0f0,0f0,0f0)
        @test isnothing(only(R.profile_plans(rows,m).report.options).preview.pose)
        rows[2].head.idx.slice=1
        groups=R.profile_plans(rows,m).report.options
        @test first(groups).preview.pose.center==(10,20,30)
        @test last(groups).preview.pose.center==(0,0,0)
    end
end
