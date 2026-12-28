@testset "MRITwixTools raw acquisition order" begin
  mktempdir() do dir
    for reverse in (false,true)
      f=synthetic_raid(joinpath(dir,"test.dat");reverse,measurements=2)
      a=readRawSiemens(f;reader=:native,measurement=2)
      b=readRawSiemens(f;measurement=2)
      @test b.channel_ids==a.channel_ids==[1,2]
      @test b.centers==a.centers
      @test length(b.profiles)==length(a.profiles)==4
      @test all(x.data==y.data && x.head.flags==y.head.flags for (x,y) in zip(a.profiles,b.profiles))
      @test readRawSiemens(f;reader=:twix,measurement=2,profiles=[4,1]).profiles[1].data==a.profiles[4].data
      @test RawAcquisitionData(f;reader=:twix,measurement=2).profiles[1].data==a.profiles[1].data
      @test_throws ArgumentError readRawSiemens(f;reader=:unknown,measurement=2)
      @test_throws ArgumentError readRawSiemens(f;reader=:twix)
    end
  end
end
