# any data: the placeholder algorithm reconstructs one image, whatever the data
testAcqData() = simulation(shepp_logan(8), Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian",
                                                             :numProfiles => 8, :numSamplingPerProfile => 8))

# the parameters' problem on an image of `shape`, solved by Tomograph
function solveWith(params, algo, acqData, A, AHA, b, shape)
  spec, penalties, constraints = params(algo, acqData, shape)
  Tg = MRIReco.Tomograms
  xdomain = Tg.ImageDomain(Tg.GridGeometry(shape); axes = (x = Tg.GridAxis(1), y = Tg.GridAxis(2), z = Tg.GridAxis(3)))
  problem = TomographicProblem(xdomain, DataTerm(A = A, AHA = AHA, b = b); storage = typeof(b), penalties,
                               constraints)
  return solve(problem, spec)
end

function testRegularizationParameters(arrayType=Array, T=Float64)

  @testset "RegularizationParameters $arrayType, $T" begin
    shape = (8, 8, 8)
    algo = PlacerHolderAlgo(EmptyForTests())
    acqData = testAcqData()
    S = MRIReco.storagetype(arrayType, T)

    @testset "Construction" begin
      rp = RegularizationParameters()
      @test rp.penalties == [L1(0.0)]
      @test isempty(rp.constraints)
      @test isnothing(rp.sparseTrafo)

      rp = RegularizationParameters(penalties = [L1(T(1e-3)), TV(T(1e-4); dims = (:x, :y))],
                                    constraints = [PositiveProjection()], sparseTrafo = "Wavelet")
      @test length(rp.penalties) == 2
      @test rp.constraints == [PositiveProjection()]
      @test rp.sparseTrafo == "Wavelet"
      rp = RegularizationParameters(sparseTrafo = ["Wavelet", nothing])
      @test rp.sparseTrafo == ["Wavelet", nothing]
    end

    @testset "Callable" begin
      # without transforms: the penalties and constraints as given
      rp = RegularizationParameters(penalties = [L1(T(1e-3)), L2(T(1e-4))], constraints = [RealProjection()])
      @test rp(algo, acqData, shape, S) == [L1(T(1e-3)), L2(T(1e-4))]

      # with a transform for the first penalty only, in the storage S
      rp = RegularizationParameters(penalties = [L1(T(1e-3)), L2(T(1e-4))], sparseTrafo = ["Wavelet", nothing])
      penalties = rp(algo, acqData, shape, S)
      @test penalties[1] isa Transformed
      @test penalties[1].term == L1(T(1e-3))
      @test LinearOperators.storage_type(penalties[1].transform) == S
      @test eltype(penalties[1].transform) == Complex{T}
      @test penalties[2] == L2(T(1e-4))

      # a single name is the transform of the first penalty; "nothing" and "" are no transform
      penalties = RegularizationParameters(penalties = [L1(T(1e-3)), L2(T(1e-4))], sparseTrafo = "Wavelet")(algo,
                    acqData, shape, S)
      @test penalties[1] isa Transformed && penalties[2] == L2(T(1e-4))
      for names in ("", "nothing", ["nothing", ""])
        rp = RegularizationParameters(penalties = [L1(T(1e-3)), L2(T(1e-4))], sparseTrafo = names)
        @test rp(algo, acqData, shape, S) == [L1(T(1e-3)), L2(T(1e-4))]
      end
      # an operator of one image for a reconstruction of one image, alone or in a vector
      W = SparseOp(Complex{T}, "Wavelet", shape; S)
      for entry in (W, [W])
        penalties = RegularizationParameters(penalties = [L1(T(1e-3))], sparseTrafo = [entry])(algo, acqData, shape, S)
        @test only(penalties).transform === W
      end
      @test RegularizationParameters(penalties = [L1(T(1e-3))], sparseTrafo = W)(algo, acqData, shape,
                                                                                 S)[1].transform === W
      @test_throws ArgumentError RegularizationParameters(penalties = [L1(T(1e-3))],
                                                          sparseTrafo = ["Wavelet", "Wavelet"])(algo, acqData, shape, S)
    end
  end
end

function testLeastSquaresSolverParameters(arrayType=Array, T=Float64)
  @testset "LeastSquaresSolverParameter $arrayType, $T" begin
    shape = (8, 8, 8)
    algo = PlacerHolderAlgo(EmptyForTests())
    acqData = testAcqData()
    S = MRIReco.storagetype(arrayType, T)


    @testset "Construction" begin
      lsp = LeastSquaresSolverParameter()
      @test lsp.solver == ADMM
      @test lsp.iterations == 30
      @test isnothing(lsp.rho)
      @test lsp.verbose == false
      @test isnothing(lsp.restart)
      @test isnothing(lsp.vary_rho)
      @test isnothing(lsp.iterationsInner)
      @test isnothing(lsp.iterationsCG)
      @test isnothing(lsp.absTol)
      @test isnothing(lsp.relTol)
      @test isnothing(lsp.tolInner)

      @test LeastSquaresSolverParameter(solver = FISTA).solver == FISTA
      @test LeastSquaresSolverParameter(solver = FISTASpec).solver == FISTASpec
      @test LeastSquaresSolverParameter(; iterations=50).iterations == 50
      lsp = LeastSquaresSolverParameter(; rho=T(1e-1))
      @test lsp.rho == T(1e-1)
      @test lsp isa LeastSquaresSolverParameter{ADMM, <:Any, T}
    end

    @testset "Validation" begin
      lsp = LeastSquaresSolverParameter(; iterations=10, rho=T(1e-2))
      @test lsp.iterations == 10

      @test_throws AssertionError LeastSquaresSolverParameter(; iterations=-1)
      @test_throws AssertionError LeastSquaresSolverParameter(; rho=T(-1))
      @test_throws AssertionError LeastSquaresSolverParameter(; iterationsInner=-1)
      @test_throws AssertionError LeastSquaresSolverParameter(; iterationsCG=-1)
      @test_throws AssertionError LeastSquaresSolverParameter(; absTol=T(-1))
      @test_throws AssertionError LeastSquaresSolverParameter(; relTol=T(-1))
      @test_throws AssertionError LeastSquaresSolverParameter(; tolInner=T(-1))
      @test_throws AssertionError LeastSquaresSolverParameter(; restart=:invalid)
      @test_throws AssertionError LeastSquaresSolverParameter(; vary_rho=:invalid)
    end

    @testset "Spec" begin
      # options the spec has are passed, nothing and options it lacks are left out
      spec, _, _ = LeastSquaresSolverParameter(; solver = FISTA, iterations = 7, iterationsCG = 3)(algo, acqData, shape)
      @test spec == FISTASpec(; iterations = 7)
      # no rho: each solver's own default, the step size of FISTA is not ADMM's penalty parameter (#305)
      @test isnothing(spec.rho)
      spec, _, _ = LeastSquaresSolverParameter(; solver = ADMM, rho = T(0.2), iterationsCG = 3)(algo, acqData, shape)
      @test spec isa ADMMSpec && spec.rho == T(0.2) && spec.iterationsCG == 3
      spec, _, _ = LeastSquaresSolverParameter(; solver = SplitBregman, iterationsInner = 4)(algo, acqData, shape)
      @test spec isa SplitBregmanSpec && spec.iterationsInner == 4
      spec, _, _ = LeastSquaresSolverParameter(; solver = CGNRSpec, iterations = 4)(algo, acqData, shape)
      @test spec == CGNRSpec(; iterations = 4)
      spec, _, _ = LeastSquaresSolverParameter(; solver = FISTA, restart = :gradient, relTol = T(1e-6))(algo, acqData, shape)
      @test spec.restart == :gradient && spec.relTol == T(1e-6)
      spec, _, _ = LeastSquaresSolverParameter(; solver = ADMM, vary_rho = :balance)(algo, acqData, shape)
      @test spec.vary_rho == :balance

      # the penalties are built per subproblem, each with its own transform
      regParams = RegularizationParameters(penalties = [L1(T(1e-3))], constraints = [PositiveProjection()],
                                           sparseTrafo = "Wavelet")
      _, penalties, constraints = LeastSquaresSolverParameter(; regParams)(algo, acqData, shape)
      @test constraints == [PositiveProjection()]
      ctx = Context(S)
      first, second = penalties(ctx), penalties(ctx)
      @test only(first) isa Transformed && only(first).term == L1(T(1e-3))
      @test only(first).transform !== only(second).transform
    end

    @testset "Solving" begin
      n = prod(shape)
      A = arrayType(rand(Complex{T}, n, n))
      AHA = A' * A
      x = arrayType(rand(Complex{T}, n))
      b = A * x
      wavelet = RegularizationParameters(penalties = [L1(T(1e-3))], sparseTrafo = "Wavelet")

      for (solver, options) in ((ADMM, (; rho = T(1e-1))), (SplitBregman, (; iterationsInner = 3, rho = T(1e-1))),
                                (FISTA, (; rho = T(0.95))), (POGM, (; rho = T(0.95))), (OptISTA, (; rho = T(0.95))))
        @testset "$solver" begin
          params = LeastSquaresSolverParameter(; solver, regParams = wavelet, iterations = 5, options...)
          @test size(solveWith(params, algo, acqData, A, AHA, b, shape)) == shape
        end
      end

      @testset "CGNR" begin
        params = LeastSquaresSolverParameter(; solver = CGNR, iterations = 5,
                                             regParams = RegularizationParameters(penalties = [L2(T(1e-3))]))
        @test size(solveWith(params, algo, acqData, A, AHA, b, shape)) == shape
      end

      # several penalties, one with a transform, and a constraint, which ADMM and SplitBregman refused before
      # (#263, #392)
      for solver in (ADMM, SplitBregman)
        @testset "$solver with several penalties and a constraint" begin
          params = LeastSquaresSolverParameter(; solver, iterations = 5,
            regParams = RegularizationParameters(penalties = [L1(T(1e-3)), TV(T(1e-4); dims = (:x, :y))],
                                                 constraints = [PositiveProjection()],
                                                 sparseTrafo = ["Wavelet", nothing]))
          image = solveWith(params, algo, acqData, A, AHA, b, shape)
          @test all(v -> isreal(v) && real(v) >= 0, parent(image))
        end
      end
    end
  end
end

for arrayType in arrayTypes
  for T in [Float32, Float64]
    testRegularizationParameters(arrayType, T)
    testLeastSquaresSolverParameters(arrayType, T)
  end
end
