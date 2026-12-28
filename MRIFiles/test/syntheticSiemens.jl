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
