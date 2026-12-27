using MRIReco, Test, Random, LinearAlgebra

@testset "Coil reconstruction presets" begin
  rng = MersenneTwister(412)
  for (nz, multislice) in ((1,true), (2,true), (4,false))
    data = randn(rng, ComplexF32, 16,16,nz,2,1,1)
    data[:,:,:,2,:,:] .= im .* data[:,:,:,1,:,:]
    a = AcquisitionData(data;enc2D=multislice)
    direct = parent(reconstruction(a,Dict{Symbol,Any}(:reco=>"direct")))
    rss = reconstruction(a,:rss)
    @test size(rss) == (16,16,nz,1,1,1)
    @test parent(rss) ≈ sqrt.(sum(abs2,direct;dims=5))
    @test eltype(rss) == Float32
    sm = coilMapsFromDirect(a;threshold=0)
    @test size(sm) == (16,16,nz,2)
    @test all(x -> isapprox(x,1;atol=1e-5),sum(abs2,sm;dims=4))
    sm[:,:,:,1] .= inv(sqrt(2f0))
    sm[:,:,:,2] .= im/sqrt(2f0)
    sense = reconstruction(a,:sense;senseMaps=sm,λ=0,iterations=4)
    @test size(sense)==size(rss)
    @test norm(abs.(parent(sense))-parent(rss))/norm(parent(rss)) < 1e-4
    cs = reconstruction(a,:cs;senseMaps=sm,iterations=3,iterationsCG=2,iterationsTV=3)
    @test size(cs)==size(rss)
    @test all(isfinite,cs) && norm(parent(cs))>0
    @test_throws DimensionMismatch reconstruction(a,:sense;senseMaps=sm[:,:,:,1:1])
    @test_throws ArgumentError reconstruction(a,:cs;λ=-1)
    @test_throws ArgumentError reconstruction(a,:unknown)
  end
end
