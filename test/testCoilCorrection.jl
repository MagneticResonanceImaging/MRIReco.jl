using MRIReco, Test, Random, LinearAlgebra
@testset "Correction maps across coil presets" begin
  rng = MersenneTwister(23)
  for nz in (1,8)
    a = AcquisitionData(randn(rng,ComplexF32,16,16,nz,2,1,1))
    tr = trajectory(a)
    z = reshape(ComplexF32.(im .* range(-250,250;length=256nz)),16,16,nz)
    maps = fill(ComplexF32(1/sqrt(2)),16,16,nz,2)
    @test_throws ArgumentError reconstruction(a,:rss;correctionMap=z)
    @test_throws ArgumentError reconstruction(a,:rss;cmap=z,correctionMap=z)
    @test_throws DimensionMismatch reconstruction(a,:cs;correctionMap=z[1:8,:,:])
    @test_throws ArgumentError reconstruction(a,:sense;correctionMap=real(z))
    tr.times .= repeat(0.0001f0 .* (0:15),16nz)
    tr.TE = 0.0008f0
    ref = reconstruction(a,Dict{Symbol,Any}(:reco=>"direct",:cmap=>z))
    rss = reconstruction(a,:rss;correctionMap=z)
    @test parent(rss) ≈ sqrt.(sum(abs2,parent(ref);dims=5))
    @test parent(reconstruction(a,:rss;cmap=z)) ≈ parent(rss)
    @test all(isfinite,reconstruction(a,:rss;cmap=fill(5f0im,size(z))))
    @test all(isfinite,coilMapsFromDirect(a;correctionMap=z))
    @test parent(reconstruction(a,:rss;cmap=zero(z))) ≈ parent(reconstruction(a,:rss))
    for method in (:sense,:cs)
      op(m) = parent(reconstruction(a,method;senseMaps=maps,correctionMap=m,
                          iterations=2,iterationsCG=2,iterationsTV=2))
      v = op(z)
      @test all(isfinite,v)
      @test norm(v-op(nothing)) > 1e-4norm(v)
    end
  end
end
