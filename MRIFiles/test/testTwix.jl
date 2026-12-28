@testset "MRITwixTools raw acquisition order" begin
  mktempdir() do dir
    for reverse in (false,true)
      f=synthetic_raid(joinpath(dir,"test.dat");channels=[0,2,19],reverse,measurements=2)
      a=readRawSiemens(f;reader=:native,measurement=2)
      b=readRawSiemens(f;measurement=2)
      @test b.channel_ids==a.channel_ids==[0,2,19]
      @test b.centers==a.centers
      @test length(b.profiles)==length(a.profiles)==4
      @test all(x.data==y.data && x.head.flags==y.head.flags for (x,y) in zip(a.profiles,b.profiles))
      @test readRawSiemens(f;reader=:twix,measurement=2,profiles=[4,1]).profiles[1].data==a.profiles[4].data
      dest=ISMRMRDFile(joinpath(dir,"test-$reverse.mrd"))
      report=convertSiemensToMRD(f,dest;measurement=2,frequency_Hz=123000000)
      @test report.reader===:twix
      @test RawAcquisitionData(f;reader=:twix,measurement=2).profiles[1].data==a.profiles[1].data
      @test all(x.data==y.data for (x,y) in zip(a.profiles,RawAcquisitionData(dest).profiles))
      @test_throws ArgumentError readRawSiemens(f;reader=:unknown,measurement=2)
      @test_throws ArgumentError readRawSiemens(f;reader=:twix)
    end
  end
end
