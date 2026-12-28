# Uses the synthetic VD/VE writer from testSiemens.jl.
@testset "Adaptive Siemens to ISMRMRD" begin
  mktempdir() do dir
    path = joinpath(dir,"input.dat")
    out = ISMRMRDFile(joinpath(dir,"converted.h5"))
    convertfile(f;kwargs...) = convertSiemensToMRD(f,out;kwargs...)
    fixture(;kwargs...) = synthetic_raid(path;kwargs...)
    freq = 123000000
    function changed_header(h)
      text = replace(h,"sKSpace."=>"newBlock.",
        "sSliceArray."=>"geometry.","lBaseResolution = 4"=>"lBaseResolution = 2",
        "lPhaseEncodingLines"=>"unusedLines","lPartitions"=>"unusedPartitions")
      """
      vendor.asNucleusInfo[0].lFrequency = $freq
      privateText = NEVER_COPY_THIS
      adjustment.dThickness = 120
      <ParamDouble."dThickness"> { 30 }
      $text
      """
    end
    f = fixture(edit_header=changed_header)
    report = convertfile(f)
    @test report.grid == (4,2,2)
    @test report.fov == (80,20,10)
    @test report.channels == 2
    @test report.frequency_source == :protocol
    @test issubset((:readout_factor,:dense_lines,:dense_partitions),report.inferred)
    raw = RawAcquisitionData(out)
    @test raw.params["H1resonanceFrequency_Hz"] == freq
    @test raw.params["reconSize"] == [4,2,2]
    @test raw.params["receiverChannels"] == size(first(raw.profiles).data,2)
    @test !occursin("NEVER_COPY_THIS",MRIFiles.h5open(h -> only(read(h["dataset/xml"])),out.filename))
    @test_throws ArgumentError convertfile(f)
    @test_throws ArgumentError convertSiemensToMRD(f,ISMRMRDFile(path))
    @test length(RawAcquisitionData(out).profiles)==4
    rm(out.filename)
    for nc in (6,15,21)
      ids = collect(0:2:2nc-2)
      f = fixture(channels=ids)
      @test convertfile(f;frequency_Hz=freq).channels == nc
      reread = RawAcquisitionData(out)
      @test reread.params["receiverChannels"] == nc
      @test all(p -> imag.(p.data[1,:]) == ids,reread.profiles)
      rm(out.filename)
    end
    f = fixture(planar=true)
    @test_throws ArgumentError convertfile(f)
    @test convertfile(f;frequency_Hz=freq).grid==(4,2,1)
    @test AcquisitionData(out).kdata == AcquisitionData(RawAcquisitionData(f)).kdata
    rm(out.filename)
    f = fixture(edit_header=h -> h*"sKSpace.lPhaseEncodingLines = 3\n")
    @test_throws ArgumentError convertfile(f;frequency_Hz=freq)
    @test convertfile(f;frequency_Hz=freq,encodedSize=(4,2,2)).grid == (4,2,2)
    rm(out.filename)
    f = fixture(measurements=2)
    @test_throws ArgumentError convertfile(f;frequency_Hz=freq)
    @test convertfile(f;frequency_Hz=freq,measurement=2).profiles == 4
    rm(out.filename)
    for opts in ((pulseq=true,),(ramp=true,),(badlength=true,),(duplicate=true,),
                 (edit_header=h -> replace(h,"dThickness"=>"missing"),))
      @test_throws ArgumentError convertfile(fixture(;opts...);frequency_Hz=freq)
      @test !ispath(out.filename)
    end
    f = fixture(pulseq=true)
    custom(t) = convertfile(f;trajectory=t,encodedSize=(2,2),encodedFOV=(20,20,1),frequency_Hz=freq)
    nodes = siemensRadialNodes([0,pi/2,pi,3pi/2],[0,0.1,0.2,0.3])
    @test_throws ArgumentError custom(nodes[:,1:end-1])
    @test custom(nodes).trajectory == :supplied
    @test kspaceNodes(trajectory(AcquisitionData(out))) == nodes
    @test size(AcquisitionData(out).kdata[1]) == (16,2)
    @test occursin("<trajectory>other</trajectory>",MRIFiles.h5open(h -> only(read(h["dataset/xml"])),out.filename))
  end
end
