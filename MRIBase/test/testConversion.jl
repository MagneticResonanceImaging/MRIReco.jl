@testset "Conversion" begin
  sx = 32
  sy = 24
  nSl = 6
  nEchos = 2
  T = ComplexF32
  kspace = ones(T,sx,sy,nSl,1,nEchos,1)

  # conversion 2D
  acq_2D = AcquisitionData(kspace,enc2D = true)
  @test acq_2D.traj[1].name == "Cartesian"
  @test size(acq_2D.kdata) == (nEchos,nSl,1)
  # conversion 3D
  acq_3D = AcquisitionData(kspace)
  @test acq_3D.traj[1].name == "Cartesian3D"
  @test size(acq_3D.kdata) == (nEchos,1,1)
end
@testset "Custom nodes retain one index per ADC sample" begin
  p = Profile(AcquisitionHeader(trajectory_dimensions=2, number_of_samples=5,
    sample_time_us=1), zeros(Float32,2,5), ones(ComplexF32,5,1))
  raw = RawAcquisitionData(minimalHeader((2,2,1),(20.0,20.0,1.0); tr_name="custom"),
                           [p,deepcopy(p)])
  a = AcquisitionData(raw)
  @test a.subsampleIndices[1] == collect(1:10)
  @test size(a.kdata[1],1) == size(kspaceNodes(trajectory(a)),2) == 10
end
