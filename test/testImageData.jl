using TomoImages: TomoImages, LPS, DefaultSpace, geometry, spacing, voxelsize, space, index_to_world, direction

@testset "Image geometry" begin
  direct(acq, sz) = reconstruction(acq, Dict{Symbol,Any}(:reco => "direct", :reconSize => sz))
  peak(img) = Tuple(argmax(abs.(parent(img))))
  R = [cosd(30) -sind(30) 0; sind(30) cosd(30) 0; 0 0 1]
  r, p, s = Tuple(R[:, 1]), Tuple(R[:, 2]), Tuple(R[:, 3])

  @testset "2D, $n x $n, oblique slices" for n in (8, 9)
    # constant k-space: a point at the center of the field of view of every slice
    tr = MRIBase.CartesianTrajectory(Float64, n, n)
    kdata = [ones(ComplexF64, n * n, 1) for e in 1:1, sl in 1:3, rep in 1:1]
    pos = [(10.0, -5.0, 20.0) .+ (j - 1) .* 2.5 .* s for j in 1:3]
    g = AcquisitionGeometry(LPS(), pos, fill(r, 3), fill(p, 3), fill(s, 3); slicethickness=2.0)
    img = direct(AcquisitionData(tr, kdata; encodingSize=(n, n), fov=(2.0n, 2.0n, 2.0), geometry=g), (n, n))
    geom = geometry(img)
    @test space(geom) == LPS()
    @test collect(spacing(geom)) ≈ [2.0, 2.0, 2.5] && collect(voxelsize(geom)) ≈ [2.0, 2.0, 2.0]
    @test direction(geom) ≈ R
    for j in 1:3
      k = Tuple(argmax(abs.(parent(img)[:, :, j, 1, 1, 1])))
      @test k == (n ÷ 2 + 1, n ÷ 2 + 1)
      @test collect(index_to_world(geom, (k..., j))) ≈ collect(pos[j])
    end
    # slices in descending order along the slice direction: the third index axis points the other way
    g2 = AcquisitionGeometry(LPS(), reverse(pos), fill(r, 3), fill(p, 3), fill(s, 3))
    geom2 = geometry(direct(AcquisitionData(tr, kdata; encodingSize=(n, n), fov=(2.0n, 2.0n, 2.0), geometry=g2), (n, n)))
    @test direction(geom2)[:, 3] ≈ -collect(s)
    @test collect(voxelsize(geom2)) ≈ [2.0, 2.0, 2.0]  # the slice thickness, from the field of view of the data
  end

  @testset "3D, $n voxels" for n in (8, 9)
    tr = MRIBase.CartesianTrajectory3D(Float64, n, n; numSlices=n)
    g = AcquisitionGeometry(LPS(), [(1.0, 2.0, 3.0)], [r], [p], [s])
    for shift in (0, 2)
      # a point `shift` voxels from the center along the second phase encoding
      nodes = kspaceNodes(tr)
      kdata = reshape([reshape(ComplexF64[exp(-2pi * im * nodes[3, j] * shift) for j in 1:size(nodes, 2)], :, 1)],
                      1, 1, 1)
      img = direct(AcquisitionData(tr, kdata; encodingSize=(n, n, n), fov=(n * 1.0, n * 2.0, n * 3.0), geometry=g),
                   (n, n, n))
      @test peak(img)[1:3] == (n ÷ 2 + 1, n ÷ 2 + 1, n ÷ 2 + 1 + shift)
      @test collect(spacing(geometry(img))) ≈ [1.0, 2.0, 3.0]
      @test collect(index_to_world(geometry(img), peak(img)[1:3])) ≈ [1.0, 2.0, 3.0] .+ 3.0 * shift .* collect(s)
    end
  end

  @testset "without geometry" begin
    n = 8
    tr = MRIBase.CartesianTrajectory(Float64, n, n)
    kdata = [ones(ComplexF64, n * n, 1) for e in 1:1, sl in 1:2, rep in 1:1]
    # as before: in DefaultSpace, the first voxel at the origin
    geom = geometry(direct(AcquisitionData(tr, kdata; encodingSize=(n, n), fov=(16.0, 8.0, 3.0)), (n, n)))
    @test space(geom) == DefaultSpace() && collect(spacing(geom)) ≈ [2.0, 1.0, 3.0]
    @test collect(index_to_world(geom, (1, 1, 1))) ≈ zeros(3)
    # the spacing follows the size of the image, not the encoding size
    @test collect(spacing(geometry(direct(AcquisitionData(tr, kdata; encodingSize=(n, n), fov=(16.0, 8.0, 3.0)),
                                          (2n, 2n))))) ≈ [1.0, 0.5, 3.0]
    # without a field of view
    @test collect(spacing(geometry(direct(AcquisitionData(tr, kdata; encodingSize=(n, n)), (n, n))))) ≈ [1.0, 1.0, 1.0]
    # slices that do not lie on one grid: as without geometry, with a warning
    g = AcquisitionGeometry(LPS(), [(0.0, 0.0, 0.0), (0.0, 1.0, 1.0)], fill(r, 2), fill(p, 2), fill(s, 2))
    acq = AcquisitionData(tr, kdata; encodingSize=(n, n), fov=(16.0, 8.0, 3.0), geometry=g)
    img = @test_logs (:warn, r"do not lie on one grid") direct(acq, (n, n))
    @test space(geometry(img)) == DefaultSpace()
    g = AcquisitionGeometry(LPS(), [(0.0, 0.0, 0.0), (0.0, 0.0, 1.0)], [r, p], [p, r], fill(s, 2))
    acq = AcquisitionData(tr, kdata; encodingSize=(n, n), fov=(16.0, 8.0, 3.0), geometry=g)
    @test space(geometry(@test_logs (:warn, r"different orientations") direct(acq, (n, n)))) == DefaultSpace()
  end

  @testset "dimensions" begin
    n = 8
    trs = [MRIBase.CartesianTrajectory(Float64, n, n; TE=te) for te in (0.01, 0.02, 0.03)]
    kdata = [ones(ComplexF64, n * n, 2) for e in 1:3, sl in 1:1, rep in 1:2]
    img = direct(AcquisitionData(trs, kdata; encodingSize=(n, n)), (n, n))
    @test keys(TomoImages.dims(img)) == (:x, :y, :z, :echo, :coil, :repetition)
    @test TomoImages.dims(img).echo ≈ [10.0, 20.0, 30.0] && TomoImages.unit(TomoImages.dims(img).echo) == "ms"
    @test TomoImages.dims(img).coil == 1:2 && TomoImages.dims(img).repetition == 1:2
    # equal echo times: indices
    trs = [MRIBase.CartesianTrajectory(Float64, n, n) for e in 1:3]
    @test TomoImages.dims(direct(AcquisitionData(trs, kdata; encodingSize=(n, n)), (n, n))).echo == 1:3
    # one echo without an echo time
    kdata1 = [ones(ComplexF64, n * n, 1) for e in 1:1, sl in 1:1, rep in 1:1]
    @test TomoImages.dims(direct(AcquisitionData(trs[1], kdata1; encodingSize=(n, n)), (n, n))).echo == 1:1
  end
end
