# Reconstructions by name and the deprecated call with a dictionary

function testSparseTrafo(N = 32)
  x = ComplexF64.(shepp_logan(N))
  params = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian", :numProfiles => N, :numSamplingPerProfile => N)
  acqData = simulation(real(x), params)

  settings = (; solver = "FISTA", iterations = 20)
  penalties = [L1(5.e-2)]
  Inone = reconstruct("standard", acqData; settings..., penalties)
  Istring = reconstruct("standard", acqData; settings..., penalties, sparseTrafo = "Wavelet")
  # an operator of your own, in the penalty or as the transform
  W = WaveletOp(ComplexF64; shape = (N, N))
  Iop = reconstruct("standard", acqData; settings..., penalties = [Transformed(W, L1(5.e-2))])

  @test Iop ≈ Istring
  @test norm(vec(Iop) - vec(Inone)) / norm(vec(Inone)) > 1e-2
  @test reconstruct("standard", acqData; settings..., penalties, sparseTrafo = W) ≈ Istring
end

function testConverted3d(N = 32, Nz = 8)
  x = ComplexF64.(shepp_logan(N))
  I = permutedims(cat([(1 - 0.1 * i) .* x for i in 0:Nz-1]..., dims = 3), [3, 1, 2])
  senseMaps = zeros(ComplexF64, Nz, N, N, 2)
  senseMaps[:, 1:N÷2, :, 1] .= 1
  senseMaps[:, N÷2+1:end, :, 2] .= 1

  params = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian3D", :numProfiles => N,
                             :numSamplingPerProfile => Nz, :numSlices => N, :senseMaps => senseMaps)
  acqData = convert3dTo2d(simulation(real(I), params))

  # reconSize and sensitivity maps given in 3D order
  Ireco = reconstruct("multiCoil", acqData; reconSize = (Nz, N, N), senseMaps, penalties = [L2(1.e-3)],
                      solver = "CGNR", iterations = 10)

  @test size(Ireco)[1:3] == (N, N, Nz)
  Iref = permutedims(I, [2, 3, 1])
  @test norm(vec(abs.(Ireco)) - vec(abs.(Iref))) / norm(vec(Iref)) < 1e-2
end

function testDeprecatedDict(N = 32)
  x = ComplexF64.(shepp_logan(N))
  params = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian", :numProfiles => N, :numSamplingPerProfile => N)
  acqData = simulation(real(x), params)

  # the entries are the keywords of the name in :reco, with a notice
  penalties = [L2(1.e-3)]
  params = Dict{Symbol, Any}(:reco => "standard", :penalties => penalties, :solver => "CGNR", :iterations => 5)
  Idict = @test_logs (:warn, r"use `reconstruct\(\"standard\"") reconstruction(acqData, params)
  @test reconstruct("standard", acqData; penalties, solver = "CGNR", iterations = 5) ≈ Idict
  @test params[:reco] == "standard"
  @test reconstruction(acqData, Dict{Symbol, Any}(:reconSize => (N, N))) ≈ reconstruct("direct", acqData)
  # values of earlier versions give the errors of `reconstruct`
  @test_throws "Solver must be one of" reconstruction(acqData, Dict{Symbol, Any}(:reco => "standard", :solver => CGNR))
end

@testset "Reconstructions by name" begin
  @testset "sparseTrafo by name and as operator" testSparseTrafo()
  @testset "3D data converted to 2D" testConverted3d()
  @testset "deprecated dictionary" testDeprecatedDict()
end
