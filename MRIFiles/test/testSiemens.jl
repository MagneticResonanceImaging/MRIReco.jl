using Test, MRIFiles, MRIBase

# A small independent little-endian fixture. No clinical data or scanner export required.
function synthetic_raid(path; edit_header=identity, channels=[1,2], duplicate=false, packed=false, missing_end=false,
                        planar=false, ramp=false, pulseq=false, badlength=false, measurements=1, reverse=false)
  io = IOBuffer()
  header = """
  sKSpace.lBaseResolution = 4
  sKSpace.lPhaseEncodingLines = 2
  sKSpace.lPartitions = 2
  sKSpace.ucTrajectory = 1
  sSliceArray.asSlice[0].dReadoutFOV = 40
  sSliceArray.asSlice[0].dPhaseFOV = 20
  sSliceArray.asSlice[0].dThickness = 10
  sRXSPEC.alDwellTime[0] = 2000
  """
  pulseq && (header *= "Pulseq = 1\n")
  if planar
    header = replace(header,"lBaseResolution = 4"=>"lBaseResolution = 2")
    header *= """
    sKSpace.ucDimension = 2
    <ParamDouble."flReadoutOSFactor"> { <Precision> 6 2.000000 }
    """
  end
  if ramp
    header *= """
    <ParamLong."alRegridMode"> { 2 }
    <ParamLong."alRegridDestSamples"> { 4 }
    <ParamDouble."aflRegridADCDuration"> { <Precision> 6 8 }
    <ParamLong."alRegridDelaySamplesTime"> { 0 }
    <ParamLong."alRegridRampupTime"> { 2 }
    <ParamLong."alRegridFlattopTime"> { 4 }
    <ParamLong."alRegridRampdownTime"> { 2 }
    """
  end
  header = edit_header(header)
  write(io,UInt32(sizeof(header)+4),header)
  for flag in (0x20,0x02000000,0x00400000)
    write(io,UInt32(192),zeros(UInt8,36),UInt64(flag),zeros(UInt8,144))
  end
  for z in 0:(planar ? 0 : 1), y in 0:1
    mask = reverse ? 0x01000000 : 0
    write(io,UInt32(192+64length(channels) + (packed ? 0x02000000 : 0)),zeros(UInt8,36),UInt64(mask))
    write(io,UInt16[4,length(channels),y,0,0,z],zeros(UInt8,24),UInt16(2),zeros(UInt8,10),
          UInt16[1,planar ? 0 : 1],zeros(UInt8,92))
    for c in channels
      write(io,UInt32(((badlength ? 63 : 64) << 8) | 2),zeros(UInt8,20),UInt16(duplicate ? 1 : c),zeros(UInt8,6))
      write(io,ComplexF32[complex(i+10y+100z,c) for i in 1:4])
    end
  end
  missing_end || write(io,UInt32(192),zeros(UInt8,36),UInt64(1),zeros(UInt8,144))
  payload = take!(io)
  open(path,"w") do f
    write(f,UInt32(0),UInt32(measurements))
    for i in 0:measurements-1
      write(f,zeros(UInt8,8),UInt64(10240+i*length(payload)),UInt64(length(payload)),zeros(UInt8,128))
    end
    write(f,zeros(UInt8,10240-position(f)),repeat(payload,measurements))
  end
  SiemensFile(path)
end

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
