using Test, MRIFiles, MRIBase

include("syntheticSiemens.jl")

@testset "Siemens VD/VE" begin
  mktempdir() do dir
    path = joinpath(dir,"fixture.dat")
    f = synthetic_raid(path)
    @test only(inspectSiemens(f)) == (profiles=4,sync=1,auxiliary=2,pulseq=false)
    x = readRawSiemens(f;profiles=3:3)
    @test x.channel_ids == [1,2]
    @test only(x.profiles).data[4,2] == 104+2im
    @test only(x.profiles).head.idx.kspace_encode_step_2 == 1
    @test only(x.profiles).head.sample_time_us == 2
    raw = RawAcquisitionData(f)
    @test raw.params["encodedSize"] == [4,2,2]
    @test AcquisitionData(raw).kdata[1][:,1] == ComplexF32[complex(i+10y+100z,1) for z=0:1 for y=0:1 for i=1:4]
    @test AcquisitionData(RawAcquisitionData(synthetic_raid(path;reverse=true))).kdata[1][1,1] == 4+im
    for opts in ((duplicate=true,), (packed=true,), (badlength=true,), (missing_end=true,))
      @test_throws ArgumentError readRawSiemens(synthetic_raid(path;opts...))
    end
    f = synthetic_raid(path; measurements=2)
    @test_throws ArgumentError readRawSiemens(f)
    @test length(readRawSiemens(f;measurement=1).profiles)==4
    @test_throws ArgumentError readRawSiemens(f;measurement=3)
    f = synthetic_raid(path;pulseq=true)
    @test_throws ArgumentError RawAcquisitionData(f)
    nodes = siemensRadialNodes([0,pi/2,pi,3pi/2], [0,0.1,0.2,0.3])
    @test nodes[:,8] ≈ Float32[0,0.3]
    custom(n) = RawAcquisitionData(f;trajectory=n,encodedSize=(2,2),encodedFOV=(20,20,1))
    @test_throws ArgumentError custom(nodes[:,1:end-1])
    @test_throws ArgumentError custom(fill(NaN,2,16))
    a = AcquisitionData(custom(nodes))
    @test size(a.kdata[1]) == (16,2)
    @test kspaceNodes(trajectory(a)) == nodes
    r = siemensRadialNodes([0.0];samples=3,dwell=1,delay=0,ramp=1,flat=1,down=1,rate=0.2)
    @test r[1,:] ≈ Float32[0.025,0.2,0.375]
    @test_throws ArgumentError siemensRadialNodes([0.0];samples=4,dwell=1,delay=0,ramp=1,flat=1,down=1,rate=1)
    @test_throws ArgumentError siemensRadialNodes(f,zeros(4);rate=10000)
    f = synthetic_raid(path;ramp=true)
    @test_throws ArgumentError RawAcquisitionData(f)
    @test_throws ArgumentError siemensRadialNodes(f,zeros(3);rate=10000)
    @test siemensRadialNodes(f,zeros(4);rate=10000)[1,1:4] ≈ Float32[0.0025,0.02,0.04,0.0575]
    plane = RawAcquisitionData(synthetic_raid(path;planar=true))
    @test plane.params["encodedSize"] == [4,2,1]
    @test plane.params["encodedFOV"] == [80,20,10]
    @test encodingSize(AcquisitionData(plane)) == (4,2)
    write(path,zeros(UInt8,7))
    @test_throws ArgumentError inspectSiemens(f)
    open(io -> write(io,zeros(UInt8,4),UInt32(1),zeros(UInt8,8),typemax(UInt64),zeros(UInt8,136)),path,"w")
    @test_throws ArgumentError inspectSiemens(f)
  end
end
