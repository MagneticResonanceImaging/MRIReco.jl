@testset "AcquisitionGeometry" begin
  LPS = MRIBase.LPS
  r, p, s = (cosd(30), sind(30), 0.0), (-sind(30), cosd(30), 0.0), (0.0, 0.0, 1.0)
  pos = [(10.0, -5.0, 20.0 + 2.5 * (j - 1)) for j in 1:3]
  g = AcquisitionGeometry(LPS(), pos, fill(r, 3), fill(p, 3), fill(s, 3); slicethickness=2.0)
  @test g.positions == pos && g.slicethickness == 2.0
  @test_throws ArgumentError AcquisitionGeometry(LPS(), pos, fill(r, 2), fill(p, 3), fill(s, 3))
  @test_throws ArgumentError AcquisitionGeometry(LPS(), NTuple{3,Float64}[], [], [], [])

  tr = MRIBase.CartesianTrajectory(Float64, 8, 8)
  kdata = [ones(ComplexF64, 64, 1) for e in 1:1, sl in 1:3, rep in 1:1]
  acq = AcquisitionData(tr, kdata; encodingSize=(8, 8), fov=(16.0, 16.0, 2.0), geometry=g)
  @test acquisitionGeometry(acq) === g
  @test acquisitionGeometry(AcquisitionData(tr, kdata; encodingSize=(8, 8))) === nothing
  # one slice too few
  @test_throws ArgumentError AcquisitionData(tr, kdata[:, 1:2, :]; encodingSize=(8, 8), geometry=g)
  # the positional constructors from before the geometry
  acq0 = AcquisitionData(acq.sequenceInfo, acq.traj, acq.kdata, acq.subsampleIndices, acq.encodingSize, acq.fov)
  @test acquisitionGeometry(acq0) === nothing
  acq0 = AcquisitionData{Float64,2}(acq.sequenceInfo, acq.traj, acq.kdata, acq.subsampleIndices, acq.encodingSize,
                                    acq.fov)
  @test acquisitionGeometry(acq0) === nothing

  # through the profile headers, which store Float32
  raw = RawAcquisitionData(acq)
  @test raw.params["geometrySpace"] == LPS()
  g2 = acquisitionGeometry(AcquisitionData(raw))
  @test g2.space == LPS() && g2.slicethickness == 2.0
  for f in (:positions, :read_dir, :phase_dir, :slice_dir)
    @test all(isapprox.(collect.(getfield(g2, f)), collect.(getfield(g, f)); atol=1e-5))
  end
  # without a geometry, the identity headers do not place the data
  raw0 = RawAcquisitionData(AcquisitionData(tr, kdata; encodingSize=(8, 8)))
  @test raw0.params["geometrySpace"] === nothing
  @test acquisitionGeometry(AcquisitionData(raw0)) === nothing
  # a reader without a space for its positions
  raw.params["geometrySpace"] = nothing
  @test acquisitionGeometry(raw) === nothing
  # headers without directions
  delete!(raw.params, "geometrySpace")
  for prof in raw.profiles
    prof.head.read_dir = (0f0, 0f0, 0f0)
  end
  @test acquisitionGeometry(raw) === nothing
end
