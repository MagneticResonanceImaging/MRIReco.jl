# A small independent little-endian fixture. No clinical data or scanner export required.
function synthetic_raid(path; edit_header=identity, channels=[1,2], duplicate=false, packed=false, missing_end=false,
                        echoes=1, adc=4, profiles=2, partitions=2, spatial=zeros(Float32,7), planar=false, ramp=false, pulseq=false, badlength=false, measurements=1, reverse=false, changed=false, partial=false)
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
  stride=32+8adc
  for echo in 0:echoes-1, z in 0:(planar ? 0 : partitions-1), y in 0:profiles-1
    partial && z==1 && y==1 && continue
    mask = reverse ? 0x01000000 : 0
    write(io,UInt32(192+stride*length(channels) + (packed ? 0x02000000 : 0)),zeros(UInt8,36),UInt64(mask))
    write(io,UInt16[adc,length(channels),y,0,0,z,echo],zeros(UInt8,22),UInt16(adc÷2),zeros(UInt8,10),
          UInt16[profiles÷2,planar ? 0 : partitions÷2],spatial,zeros(UInt8,64))
    for c in (changed && y==1 ? Base.reverse(channels) : channels)
      write(io,UInt32(((badlength ? stride-1 : stride) << 8) | 2),zeros(UInt8,20),UInt16(duplicate ? 1 : c),zeros(UInt8,6))
      write(io,ComplexF32[complex(i+10y+100z+1000echo,c) for i in 1:adc])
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
  path
end
