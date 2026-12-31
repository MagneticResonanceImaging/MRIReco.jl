# Reconstructions that failed or gave wrong results before the iterative reconstructions were moved to
# TomographicProblems.jl; the testsets name the issues.

function regressionData(N = 24, nCoils = 4)
  x = ComplexF64[hypot(i - N / 2, j - N / 2) < N / 3 for i in 1:N, j in 1:N]
  maps = reshape(reduce(hcat, [vec(ComplexF64[exp(2im * pi * c * (i + 2j) / (4N)) for i in 1:N, j in 1:N])
                               for c in 1:nCoils]), N, N, 1, nCoils) ./ sqrt(nCoils)
  tr = trajectory(Float64, "Cartesian", N, N)
  F = fourierEncodingOp((N, N), tr, "fast")
  coilData = reduce(hcat, [F * vec(x .* maps[:, :, 1, c]) for c in 1:nCoils])
  acq(kdata) = AcquisitionData([deepcopy(tr) for _ in 1:size(kdata, 1)], kdata; encodingSize = (N, N))
  return x, maps, coilData, acq
end

# penalties built for each subproblem
@parameter struct OwnL1 <: AbstractPenaltyParameters
  lambda::Float64 = 0.1
end
(params::OwnL1)(::Type{<:AbstractIterativeMRIRecoAlgorithm}, reconSize::NTuple, ctx::Context) = [L1(params.lambda)]

relerr(r, x) = norm(vec(r) - vec(x)) / norm(x)

function testRegressions()
  N = 24
  x, maps, coilData, acq = regressionData(N)
  settings = (; reconSize = (N, N), solver = "CGNR", penalties = [L2(1e-8)], iterations = 20)
  sense = (; settings..., senseMaps = maps)

  @testset "repetitions of multiCoilMultiEcho and subspace (#338)" begin
    data = acq([rep * coilData for _ in 1:1, _ in 1:1, rep in 1:2])
    for reco in ("multiCoil", "multiCoilMultiEcho")
      r = reconstruct(reco, data; sense...)
      @test norm(r[:, :, 1, 1, 1, 2]) / norm(r[:, :, 1, 1, 1, 1]) ≈ 2 rtol = 1e-6
    end
    r = reconstruct("multiCoilMultiEchoSubspace", data; sense..., basis = ComplexF64[1;;])
    @test norm(r[:, :, 1, 1, 1, 2]) / norm(r[:, :, 1, 1, 1, 1]) ≈ 2 rtol = 1e-6
  end

  @testset "subspace: the echo axis and encoding operators of your own" begin
    # with echo times, the echoes of multiCoilMultiEcho hold them, the basis coefficients of the subspace their indices
    trs = [trajectory(Float64, "Cartesian", N, N; TE) for TE in (0.01, 0.02)]
    data = AcquisitionData(trs, [coilData for _ in 1:2, _ in 1:1, _ in 1:1]; encodingSize = (N, N))
    basis = ComplexF64[1 0; 0 1]
    @test collect(axis(reconstruct("multiCoilMultiEcho", data; sense...), :echo)) ≈ [10, 20]
    sub = reconstruct("multiCoilMultiEchoSubspace", data; sense..., basis)
    @test axis(sub, :echo) == 1:2
    # the encoding operators of your own of the contrasts of each slice, which the subspace projects on the basis
    function subspace(inner)
      solverParams = LeastSquaresSolverParameter(solver = CGNRSpec(iterations = 20),
                                                 regParams = RegularizationParameters(penalties = [L2(1e-8)]))
      algo = MultiCoilMultiEchoSubspaceReconstruction(; reconSize = (N, N), solverParams,
                                                      coilParams = CoilParameters(; senseMaps = maps),
                                                      encodingParams = SubspaceEncodingParameters(; inner, basis),
                                                      weightingParams = UniformWeightingParameters())
      return reconstruct(algo, data)
    end
    E = encodingOp_multiEcho_parallel(data, (N, N), maps)
    @test subspace(CustomEncodingParameters(; encodingOps = [E])) ≈ subspace(EncodingParameters())
  end

  @testset "noise decorrelation with several contrasts (#338)" begin
    noise = randn(Xoshiro(1), ComplexF64, 1000, size(coilData, 2)) * (I + 0.3 * ones(size(coilData, 2), size(coilData, 2)))
    for nCont in (1, 2)
      data = acq([coilData for _ in 1:nCont, _ in 1:1, _ in 1:1])
      r = reconstruct("multiCoilMultiEcho", data; sense..., noiseData = noise)
      @test all(relerr(r[:, :, 1, c, 1, 1], x) < 1e-4 for c in 1:nCont)
    end
  end

  @testset "serial and threaded give the same image (#338)" begin
    # two slices and two repetitions, four subproblems that run in parallel, with the transform by name and built by a
    # function for each subproblem
    data = acq([(z + rep) * coilData for _ in 1:2, z in 1:2, rep in 1:2])
    wavelets(S, reconSize) = WaveletOp(eltype(S); shape = reconSize, S)
    cs = (; reconSize = (N, N), solver = "ADMM", penalties = [L1(5e-4)], iterations = 20,
          senseMaps = repeat(maps, 1, 1, 2, 1))
    for reco in ("multiCoilMultiEcho", "multiCoilMultiEchoSubspace"), sparseTrafo in ("Wavelet", wavelets)
      extra = reco == "multiCoilMultiEchoSubspace" ? (; basis = ComplexF64[1 0; 0 1]) : (;)
      run(scheduler) = reconstruct(reco, data; cs..., extra..., scheduler, sparseTrafo)
      threaded = run(DynamicScheduler())
      @test all(relerr(threaded[:, :, z, 1, 1, rep] / (z + rep), x) < 1e-2 for z in 1:2, rep in 1:2)
      @test run(SerialScheduler()) ≈ threaded
    end
  end

  @testset "ADMM and SplitBregman without a transform, with a constraint (#392, #396, #263)" begin
    single = acq(reshape([coilData[:, 1:1] for _ in 1:2], 2, 1, 1))
    multi = acq([coilData for _ in 1:2, _ in 1:1, _ in 1:1])
    for solver in ("ADMM", "SplitBregman")
      p = (; reconSize = (N, N), iterations = 3, solver)
      penalties = [L1(5e-4)]
      @test size(reconstruct("multiEcho", single; p..., penalties)) == (N, N, 1, 2, 1, 1)
      @test size(reconstruct("multiCoilMultiEcho", multi; p..., penalties, senseMaps = maps)) == (N, N, 1, 2, 1, 1)
      @test size(reconstruct("multiCoilMultiEchoSubspace", multi; p..., penalties, senseMaps = maps,
                             basis = ComplexF64[1 0; 0 1])) == (N, N, 1, 2, 1, 1)
      r = reconstruct("standard", single; p..., enforcePositive = true, penalties = [L1(5e-4), TV(5e-5; dims = (:x, :y))],
                      sparseTrafo = ["Wavelet", nothing])
      @test all(v -> isreal(v) && real(v) >= 0, parent(r))
    end
  end

  @testset "uniform and custom weights with several coils (#392, #396)" begin
    data = acq(reshape([coilData], 1, 1, 1))
    for reco in ("standard", "multiCoil")
      p = reco == "multiCoil" ? sense : settings
      weights = [fill(ComplexF64(1 / N), size(coilData, 1))]
      uniform = reconstruct(reco, data; p..., weighting = "uniform")
      @test reconstruct(reco, data; p..., weighting = "custom", weights) ≈ uniform
      @test reconstruct(reco, data; p..., weightingParams = CustomWeightingParameters(; weights)) ≈ uniform
    end
  end

  @testset "encoding operators of all contrasts per slice (#396)" begin
    data = acq([coilData for _ in 1:2, _ in 1:1, _ in 1:1])
    encodingParams = CustomEncodingParameters(; encodingOps = [encodingOp_multiEcho_parallel(data, (N, N), maps; slice = 1)])
    r = reconstruct("multiCoilMultiEcho", data; sense..., encodingParams)
    @test relerr(r[:, :, 1, 2, 1, 1], x) < 1e-4
    single = acq(reshape([coilData[:, 1:1] for _ in 1:2], 2, 1, 1))
    encodingParams = CustomEncodingParameters(; encodingOps = [encodingOp_multiEcho(single, (N, N); slice = 1)])
    @test size(reconstruct("multiEcho", single; settings..., encodingParams)) == (N, N, 1, 2, 1, 1)
  end

  @testset "3D-encoded data in all iterative types" begin
    Nz = 4
    vol = permutedims(cat([(1 - 0.1k) * x for k in 0:Nz-1]...; dims = 3), (3, 1, 2))      # Nz x N x N
    maps3 = zeros(ComplexF64, Nz, N * N, 2)
    maps3[:, 1:N*N÷2, 1] .= 1
    maps3[:, N*N÷2+1:end, 2] .= 1
    maps3 = reshape(maps3, Nz, N, N, 2)
    simParams = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian3D", :numProfiles => N,
                                  :numSamplingPerProfile => Nz, :numSlices => N)
    single = simulation(real(vol), simParams)
    coils = simulation(real(vol), merge(simParams, Dict{Symbol, Any}(:senseMaps => maps3)))
    echoes(a) = AcquisitionData([deepcopy(a.traj[1]) for _ in 1:2], [a.kdata[1] for _ in 1:2, _ in 1:1, _ in 1:1];
                                encodingSize = a.encodingSize)
    p = (; settings..., reconSize = (Nz, N, N))
    coil = (; senseMaps = maps3)
    for (reco, data, extra) in [("standard", echoes(single), (;)), ("multiEcho", echoes(single), (;)),
                                ("multiCoil", echoes(coils), coil), ("multiCoilMultiEcho", echoes(coils), coil),
                                ("multiCoilMultiEchoSubspace", echoes(coils), (; coil..., basis = ComplexF64[1 0; 0 1]))]
      r = reconstruct(reco, data; p..., extra...)
      @test size(r) == (Nz, N, N, 2, 1, 1)
      @test relerr(r[:, :, :, 2, 1, 1], vol) < 1e-4
    end
  end

  @testset "own sparsifying transforms per image (CustomSparsityParameters before)" begin
    data = acq([coilData for _ in 1:2, _ in 1:1, _ in 1:1])
    single = acq(reshape([coilData[:, 1:1] for _ in 1:2], 2, 1, 1))
    W() = WaveletOp(ComplexF64; shape = (N, N))
    p = (; reconSize = (N, N), solver = "ADMM", iterations = 5, scheduler = :serial)
    penalties = [L1(5e-4)]
    coil = (; senseMaps = maps)
    cases = [("standard", single, W(), (;)), ("multiEcho", single, [W(), W()], (;)), ("multiCoil", data, [W()], coil),
             ("multiCoilMultiEcho", data, [W(), W()], coil),
             ("multiCoilMultiEchoSubspace", data, [W(), W()], (; coil..., basis = ComplexF64[1 0; 0 1]))]
    for (reco, d, ops, extra) in cases
      q = (; p..., extra...)
      # the default wavelet by name and as operators give the same image
      byname = reconstruct(reco, d; q..., penalties, sparseTrafo = "Wavelet")
      @test reconstruct(reco, d; q..., penalties, sparseTrafo = [ops]) ≈ byname
      # built by a function for each image, and with penalties built by parameters
      @test reconstruct(reco, d; q..., penalties, sparseTrafo = (S, sz) -> WaveletOp(eltype(S); shape = sz, S)) ≈ byname
      @test reconstruct(reco, d; q..., penalties = OwnL1(), lambda = 5e-4, sparseTrafo = "Wavelet") ≈ byname
    end
    # a name per image
    byname = reconstruct("multiEcho", single; p..., penalties, sparseTrafo = "Wavelet")
    @test reconstruct("multiEcho", single; p..., penalties, sparseTrafo = [["Wavelet", "Wavelet"]]) ≈ byname
    # the number and the size are checked, with the reconstruction type in the message
    @test_throws "MultiEchoReconstruction reconstructs 2 images" reconstruct("multiEcho", single; p..., penalties,
                                                                             sparseTrafo = W())
    @test_throws "give 2 sparsifying transforms" reconstruct("multiEcho", single; p..., penalties, sparseTrafo = [[W()]])
    @test_throws DimensionMismatch reconstruct("multiEcho", single; p..., penalties,
                                               sparseTrafo = [[W(), WaveletOp(ComplexF64; shape = (N, 2N))]])
    @test_throws "TV acts along named dimensions" reconstruct("multiEcho", single; p..., sparseTrafo = "Wavelet",
                                                              penalties = [TV(1e-3; dims = (:x, :y))])
    @test_throws "nested vector" reconstruct("multiEcho", single; p..., penalties, sparseTrafo = [W(), W()])
  end
end

@testset "Regressions" testRegressions()
