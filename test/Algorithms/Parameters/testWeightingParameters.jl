function testWeightingParameters(arrayType=Array, T=Float64)
  @testset "Weighting Parameters $arrayType, $T" begin
    @testset "Construction" begin
      # DensityWeightingParameters - default
      dwp = DensityWeightingParameters()
      @test dwp isa DensityWeightingParameters

      # UniformWeightingParameters - default  
      uwp = UniformWeightingParameters()
      @test uwp isa UniformWeightingParameters

      # CustomWeightingParameters - with weights
      weights = Vector{Complex{T}}[[T(1), T(2)], [T(3), T(4)]]
      cwp = CustomWeightingParameters(; weights=weights)
      @test cwp.weights === weights

      # CustomWeightingParameters - empty weights
      cwp_empty = CustomWeightingParameters(; weights=Vector{Complex{T}}[])
      @test cwp_empty.weights == Vector{Complex{T}}[]
    end



    # data in the precision T
    N = 32
    x = Complex{T}.(shepp_logan(N))
    tr = trajectory(T, "Cartesian", N, N)
    kdata = fourierEncodingOp((N, N), tr, "fast") * vec(x)
    acqData = AcquisitionData([tr], reshape([reshape(kdata, :, 1)], 1, 1, 1); encodingSize = (N, N))
    @test acqData isa AcquisitionData{T}

    shape = encodingSize(acqData)

    @testset "DensityWeightingParameters" begin
      dwp = DensityWeightingParameters()
      weights = dwp(acqData, shape)
      
      @test weights isa Vector
      @test length(weights) == MRIBase.numContrasts(acqData)
      @test all(w -> eltype(w) == Complex{T} && length(w) == length(kdata), weights)
    end

    @testset "UniformWeightingParameters" begin
      uwp = UniformWeightingParameters()
      weights = uwp(acqData, shape)
      
      @test weights isa Vector
      @test length(weights) == MRIBase.numContrasts(acqData)
      @test all(w -> eltype(w) == Complex{T} && length(w) == length(kdata), weights)

      # Check uniform weight value
      expected_weight = T(1) / sqrt(prod(shape))
      for weight_vec in weights
        @test all(w -> abs(w - Complex{T}(expected_weight)) < T(1e-10), weight_vec)
      end
    end

    @testset "CustomWeightingParameters" begin
      custom_weights = Vector{Complex{T}}[randn(T, N * N)]
      cwp = CustomWeightingParameters(; weights=custom_weights)
      result = cwp(acqData, shape)
      
      @test result === custom_weights
    end

    @testset "the weights act in the reconstruction" begin
      # custom weights with the uniform values give the image of uniform weights, others give another image
      function reco(weightingParams)
        solverParams = LeastSquaresSolverParameter(solver = CGNR, iterations = 3, regParams = RegularizationParameters(
                                                   penalties = [L2(T(1e-3))]))
        params = StandardIterativeParameters(; reconSize = shape, encodingParams = EncodingParameters(),
                                             weightingParams, solverParams)
        return reconstruct(StandardReconstruction(params), acqData)
      end
      uniform = UniformWeightingParameters()
      same = reco(CustomWeightingParameters(; weights = uniform(acqData, shape)))
      @test same ≈ reco(uniform)
      ramp = Vector{Complex{T}}[Complex{T}.(range(T(0.5), T(1.5); length = length(kdata)))]
      @test !(reco(CustomWeightingParameters(; weights = ramp)) ≈ same)
    end

    @testset "CustomWeightingParameters validation" begin
      numContr = MRIBase.numContrasts(acqData)
      
      # Test: wrong number of contrasts
      wrong_contr_weights = Vector{Complex{T}}[fill(Complex{T}(1), 2) for _ in 1:(numContr + 1)]
      cwp_wrong = CustomWeightingParameters(; weights=wrong_contr_weights)
      @test_throws DimensionMismatch cwp_wrong(acqData, shape)
      
      # Test: wrong number of samples per contrast
      wrong_samples_weights = Vector{Complex{T}}[fill(Complex{T}(1), 100) for _ in 1:numContr]
      cwp_wrong2 = CustomWeightingParameters(; weights=wrong_samples_weights)
      @test_throws DimensionMismatch cwp_wrong2(acqData, shape)
    end
  end
end

for arrayType in arrayTypes
  for T in [Float32, Float64]
    testWeightingParameters(arrayType, T)
  end
end