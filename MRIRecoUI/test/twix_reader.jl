using Test, MRIRecoUI
if !isdefined(MRIRecoUI,:SiemensReader)
    MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","siemens_reader.jl"))
end
isdefined(@__MODULE__,:synthetic_raid) || include("siemens_fixture.jl")

@testset "Siemens reader selection and bounded profile decoding" begin
    R=MRIRecoUI.SiemensReader
    mktempdir() do dir
        path=joinpath(dir,"fixture.dat")
        synthetic_raid(path;channels=[0,1,19],reverse=true,measurements=2)
        @test R.decoder(path).reader===:twix
        @test_throws R.Rejected R.decoder(path,:unknown)
        a,b=map((:twix,:native)) do reader
            source=R.decoder(path,reader)
            open(path) do io
                d=R.inspect(io,2;source).detail
                @test d.ids==[0,1,19]
                @test d.reversed==d.profiles
                index=R.siemens_index(io,R.raid_entries(seekstart(io))[2])
                offsets=index.offsets[[4,1]]
                R.readRawSiemens(io,offsets,(d.samples,d.channels),d.ids,d.dwell;source).raw.profiles
            end
        end
        @test length(a)==length(b)==2
        @test all(x.data==y.data && x.head.flags==y.head.flags for (x,y) in zip(a,b))
        @test a[1].data[1,3]==111+19im
        @test a[2].data[1,3]==1+19im
    end
end
