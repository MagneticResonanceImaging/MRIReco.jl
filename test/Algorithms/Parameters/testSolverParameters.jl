# the parameters' problem on an image of `shape`, solved by TomographicProblems
function solveWith(params, algo, A, AHA, b, shape)
  spec, penalties, constraints = params(algo, shape, 1)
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
    S = MRIReco.storagetype(arrayType, T)

    ctx = Context(S)

    @testset "Construction" begin
      rp = RegularizationParameters()
      @test isempty(rp.penalties) && isnothing(rp.sparseTrafo)
      @test rp.constraints == ConstraintParameters(; enforceReal = false, enforcePositive = false)

      rp = RegularizationParameters(penalties = [L1(T(1e-3)), TV(T(1e-4); dims = (:x, :y))],
                                    constraints = [PositiveProjection()], sparseTrafo = ["Wavelet", nothing])
      @test length(rp.penalties) == 2 && rp.constraints == [PositiveProjection()]
      @test rp.sparseTrafo == ["Wavelet", nothing]
    end

    @testset "Constraints" begin
      algoT = PlacerHolderAlgo
      @test isempty(ConstraintParameters()(algoT, shape, ctx))
      @test ConstraintParameters(; enforceReal = true)(algoT, shape, ctx) == [RealProjection()]
      @test ConstraintParameters(; enforceReal = true, enforcePositive = true)(algoT, shape, ctx) == [PositiveProjection()]
    end

    @testset "Callable" begin
      penalties = [L1(T(1e-3)), L2(T(1e-4))]
      # without transforms: the penalties as given
      @test RegularizationParameters(; penalties)(algo, shape, 1, ctx) == penalties

      # with a transform for the first penalty only, in the storage S
      built = RegularizationParameters(; penalties, sparseTrafo = ["Wavelet", nothing])(algo, shape, 1, ctx)
      @test built[1] isa Transformed && built[1].term == L1(T(1e-3)) && built[2] == L2(T(1e-4))
      @test LinearOperators.storage_type(built[1].transform) == S
      @test eltype(built[1].transform) == Complex{T}

      # a single name is the transform of the first penalty, "" is no transform
      built = RegularizationParameters(; penalties, sparseTrafo = "Wavelet")(algo, shape, 1, ctx)
      @test built[1] isa Transformed && built[2] == L2(T(1e-4))
      for sparseTrafo in ("", ["", ""])
        @test RegularizationParameters(; penalties, sparseTrafo)(algo, shape, 1, ctx) == penalties
      end
      # an operator of one image for a reconstruction of one image, alone or in a vector
      W = SparseOp(Complex{T}, "Wavelet", shape; S)
      for entry in (W, [W])
        penalties = RegularizationParameters(penalties = [L1(T(1e-3))], sparseTrafo = [entry])(algo, shape, 1, ctx)
        @test only(penalties).transform === W
      end
      @test RegularizationParameters(penalties = [L1(T(1e-3))], sparseTrafo = W)(algo, shape, 1, ctx)[1].transform === W
      @test_throws ArgumentError RegularizationParameters(penalties = [L1(T(1e-3))],
                                                          sparseTrafo = ["Wavelet", "Wavelet"])(algo, shape, 1, ctx)
    end
  end
end

function testLeastSquaresSolverParameters(arrayType=Array, T=Float64)
  @testset "LeastSquaresSolverParameter $arrayType, $T" begin
    shape = (8, 8, 8)
    algo = PlacerHolderAlgo(EmptyForTests())
    S = MRIReco.storagetype(arrayType, T)


    @testset "Construction" begin
      @test LeastSquaresSolverParameter().solver == ADMMSpec(; iterations = 30)
      spec = FISTASpec(; iterations = 7, restart = :gradient)
      @test first(LeastSquaresSolverParameter(; solver = spec)(algo, shape, 1)) === spec
      @test_throws "needs single rows" LeastSquaresSolverParameter(; solver = KaczmarzSpec())(algo, shape, 1)
    end

    @testset "Penalties per subproblem" begin
      # the penalties are built per subproblem, each with its own transform
      regParams = RegularizationParameters(penalties = [L1(T(1e-3))], constraints = [PositiveProjection()],
                                           sparseTrafo = "Wavelet")
      _, penalties, constraints = LeastSquaresSolverParameter(; regParams)(algo, shape, 1)
      ctx = Context(S)
      @test constraints(ctx) == [PositiveProjection()]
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

      iterations = 5
      for solver in (ADMMSpec(; iterations), SplitBregmanSpec(; iterations, iterationsInner = 3),
                     FISTASpec(; iterations, rho = 0.95), POGMSpec(; iterations, rho = 0.95),
                     OptISTASpec(; iterations, rho = 0.95))
        @testset "$(nameof(typeof(solver)))" begin
          params = LeastSquaresSolverParameter(; solver, regParams = wavelet)
          @test size(solveWith(params, algo, A, AHA, b, shape)) == shape
        end
      end

      @testset "CGNR" begin
        params = LeastSquaresSolverParameter(; solver = CGNRSpec(; iterations),
                                             regParams = RegularizationParameters(penalties = [L2(T(1e-3))]))
        @test size(solveWith(params, algo, A, AHA, b, shape)) == shape
      end

      # several penalties, one with a transform, and a constraint, which ADMM and SplitBregman refused before
      # (#263, #392)
      for solver in (ADMMSpec(; iterations), SplitBregmanSpec(; iterations))
        @testset "$(nameof(typeof(solver))) with several penalties and a constraint" begin
          params = LeastSquaresSolverParameter(; solver,
            regParams = RegularizationParameters(penalties = [L1(T(1e-3)), TV(T(1e-4); dims = (:x, :y))],
                                                 constraints = [PositiveProjection()],
                                                 sparseTrafo = ["Wavelet", nothing]))
          image = solveWith(params, algo, A, AHA, b, shape)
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
