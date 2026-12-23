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

relerr(r, x) = norm(vec(r) - vec(x)) / norm(x)

function testRegressions()
  N = 24
  x, maps, coilData, acq = regressionData(N)
  sense = Dict{Symbol, Any}(:reconSize => (N, N), :senseMaps => maps, :solver => CGNR, :penalties => [L2(1e-8)],
                            :iterations => 20)

  @testset "repetitions of multiCoilMultiEcho and subspace (#338)" begin
    data = acq([rep * coilData for _ in 1:1, _ in 1:1, rep in 1:2])
    for reco in ("multiCoil", "multiCoilMultiEcho")
      r = reconstruction(data, merge(sense, Dict{Symbol, Any}(:reco => reco)))
      @test norm(r[:, :, 1, 1, 1, 2]) / norm(r[:, :, 1, 1, 1, 1]) ≈ 2 rtol = 1e-6
    end
    r = reconstruction(data, merge(sense, Dict{Symbol, Any}(:reco => "multiCoilMultiEchoSubspace", :basis => ComplexF64[1;;])))
    @test norm(r[:, :, 1, 1, 1, 2]) / norm(r[:, :, 1, 1, 1, 1]) ≈ 2 rtol = 1e-6
  end

  @testset "subspace: the echo axis and encoding operators of your own" begin
    # with echo times, the echoes of multiCoilMultiEcho hold them, the basis coefficients of the subspace their indices
    trs = [trajectory(Float64, "Cartesian", N, N; TE) for TE in (0.01, 0.02)]
    data = AcquisitionData(trs, [coilData for _ in 1:2, _ in 1:1, _ in 1:1]; encodingSize = (N, N))
    basis = ComplexF64[1 0; 0 1]
    @test collect(axis(reconstruction(data, merge(sense, Dict{Symbol, Any}(:reco => "multiCoilMultiEcho"))), :echo)) ≈
          [10, 20]
    sub = reconstruction(data, merge(sense, Dict{Symbol, Any}(:reco => "multiCoilMultiEchoSubspace", :basis => basis)))
    @test axis(sub, :echo) == 1:2
    # the encoding operators of your own of the contrasts of each slice, which the subspace projects on the basis
    function subspace(inner)
      solverParams = LeastSquaresSolverParameter(solver = CGNR, iterations = 20,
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
      p = merge(sense, Dict{Symbol, Any}(:reco => "multiCoilMultiEcho", :noiseData => noise))
      r = reconstruction(data, p)
      @test all(relerr(r[:, :, 1, c, 1, 1], x) < 1e-4 for c in 1:nCont)
    end
  end

  @testset "serial and threaded give the same image (#338)" begin
    # two slices and two repetitions, four subproblems that run in parallel, with the transform by name and built by a
    # function for each subproblem
    data = acq([(z + rep) * coilData for _ in 1:2, z in 1:2, rep in 1:2])
    wavelets(S, reconSize) = WaveletOp(eltype(S); shape = reconSize, S)
    cs = Dict{Symbol, Any}(:reconSize => (N, N), :solver => ADMM, :penalties => [L1(1e-3)], :iterations => 20,
                           :senseMaps => repeat(maps, 1, 1, 2, 1))
    for reco in ("multiCoilMultiEcho", "multiCoilMultiEchoSubspace"), sparseTrafo in ("Wavelet", wavelets)
      function run(scheduler)
        plan = MRIRecoPlan(reco)
        setAll!(plan; cs..., scheduler, sparseTrafo)
        reco == "multiCoilMultiEchoSubspace" && setAll!(plan; basis = ComplexF64[1 0; 0 1])
        return reconstruct(build(plan), data)
      end
      threaded = run(DynamicScheduler())
      @test all(relerr(threaded[:, :, z, 1, 1, rep] / (z + rep), x) < 1e-2 for z in 1:2, rep in 1:2)
      @test run(SerialScheduler()) ≈ threaded
    end
  end

  @testset "ADMM and SplitBregman without a transform, with a constraint (#392, #396, #263)" begin
    single = acq(reshape([coilData[:, 1:1] for _ in 1:2], 2, 1, 1))
    multi = acq([coilData for _ in 1:2, _ in 1:1, _ in 1:1])
    base = Dict{Symbol, Any}(:reconSize => (N, N), :iterations => 3)
    for solver in (ADMM, SplitBregman)
      p = merge(base, Dict{Symbol, Any}(:solver => solver, :penalties => [L1(1e-3)]))
      @test size(reconstruction(single, merge(p, Dict{Symbol, Any}(:reco => "multiEcho")))) == (N, N, 1, 2, 1, 1)
      @test size(reconstruction(multi, merge(p, Dict{Symbol, Any}(:reco => "multiCoilMultiEcho", :senseMaps => maps)))) ==
            (N, N, 1, 2, 1, 1)
      @test size(reconstruction(multi, merge(p, Dict{Symbol, Any}(:reco => "multiCoilMultiEchoSubspace", :senseMaps => maps,
                                                                    :basis => ComplexF64[1 0; 0 1])))) == (N, N, 1, 2, 1, 1)
      r = reconstruction(single, merge(p, Dict{Symbol, Any}(:reco => "standard", :constraints => [PositiveProjection()],
                                                              :penalties => [L1(1e-3), TV(1e-4; dims = (:x, :y))],
                                                              :sparseTrafo => ["Wavelet", nothing])))
      @test all(v -> isreal(v) && real(v) >= 0, parent(r))
    end
  end

  @testset "uniform and custom weights with several coils (#392, #396)" begin
    data = acq(reshape([coilData], 1, 1, 1))
    for reco in ("standard", "multiCoil")
      extra = reco == "multiCoil" ? Dict{Symbol, Any}(:senseMaps => maps) : Dict{Symbol, Any}()
      p = merge(sense, extra, Dict{Symbol, Any}(:reco => reco, :densityWeighting => false))
      @test size(reconstruction(data, p), 1) == N
      w = [fill(ComplexF64(1 / N), size(coilData, 1))]
      p = merge(sense, extra, Dict{Symbol, Any}(:reco => reco, :weights => w))
      @test size(reconstruction(data, p), 1) == N
    end
  end

  @testset "encoding operators of all contrasts per slice (#396)" begin
    data = acq([coilData for _ in 1:2, _ in 1:1, _ in 1:1])
    p = merge(sense, Dict{Symbol, Any}(:reco => "multiCoilMultiEcho",
                                       :encodingOps => [encodingOp_multiEcho_parallel(data, (N, N), maps; slice = 1)]))
    r = reconstruction(data, p)
    @test relerr(r[:, :, 1, 2, 1, 1], x) < 1e-4
    single = acq(reshape([coilData[:, 1:1] for _ in 1:2], 2, 1, 1))
    p = Dict{Symbol, Any}(:reconSize => (N, N), :solver => CGNR, :penalties => [L2(1e-8)], :iterations => 20,
                          :reco => "multiEcho", :encodingOps => [encodingOp_multiEcho(single, (N, N); slice = 1)])
    @test size(reconstruction(single, p)) == (N, N, 1, 2, 1, 1)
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
    p = Dict{Symbol, Any}(:reconSize => (Nz, N, N), :solver => CGNR, :penalties => [L2(1e-8)], :iterations => 20,
                          :senseMaps => maps3)
    for (reco, data, extra) in [("standard", echoes(single), ()), ("multiEcho", echoes(single), ()),
                                ("multiCoil", echoes(coils), ()), ("multiCoilMultiEcho", echoes(coils), ()),
                                ("multiCoilMultiEchoSubspace", echoes(coils), (:basis => ComplexF64[1 0; 0 1],))]
      r = reconstruction(data, merge(p, Dict{Symbol, Any}(:reco => reco, extra...)))
      @test size(r) == (Nz, N, N, 2, 1, 1)
      @test relerr(r[:, :, :, 2, 1, 1], vol) < 1e-4
    end
  end

  @testset "own sparsifying transforms per image (CustomSparsityParameters before)" begin
    data = acq([coilData for _ in 1:2, _ in 1:1, _ in 1:1])
    single = acq(reshape([coilData[:, 1:1] for _ in 1:2], 2, 1, 1))
    W() = WaveletOp(ComplexF64; shape = (N, N))
    p = Dict{Symbol, Any}(:reconSize => (N, N), :solver => ADMM, :penalties => [L1(1e-3)], :iterations => 5,
                          :scheduler => :serial, :senseMaps => maps)
    cases = [("standard", single, W()), ("multiEcho", single, [W(), W()]), ("multiCoil", data, [W()]),
             ("multiCoilMultiEcho", data, [W(), W()]), ("multiCoilMultiEchoSubspace", data, [W(), W()])]
    for (reco, d, ops) in cases
      q = merge(p, Dict{Symbol, Any}(:reco => reco))
      reco == "multiCoilMultiEchoSubspace" && (q[:basis] = ComplexF64[1 0; 0 1])
      # the default wavelet by name and as operators give the same image
      byname = reconstruction(d, merge(q, Dict{Symbol, Any}(:sparseTrafo => "Wavelet")))
      @test reconstruction(d, merge(q, Dict{Symbol, Any}(:sparseTrafo => [ops]))) ≈ byname
      # built by a function for each image, as a Symbol, and in penalties built by a function
      @test reconstruction(d, merge(q, Dict{Symbol, Any}(:sparseTrafo => (S, sz) -> WaveletOp(eltype(S); shape = sz,
                                                                                               S)))) ≈ byname
      @test reconstruction(d, merge(q, Dict{Symbol, Any}(:sparseTrafo => :Wavelet))) ≈ byname
      @test reconstruction(d, merge(q, Dict{Symbol, Any}(:penalties => (S, sz) -> [L1(1e-3)],
                                                         :sparseTrafo => "Wavelet"))) ≈ byname
    end
    # a name per image, and a single penalty that is not in a vector
    q = merge(p, Dict{Symbol, Any}(:reco => "multiEcho"))
    byname = reconstruction(single, merge(q, Dict{Symbol, Any}(:sparseTrafo => "Wavelet")))
    @test reconstruction(single, merge(q, Dict{Symbol, Any}(:sparseTrafo => [["Wavelet", "Wavelet"]]))) ≈ byname
    @test reconstruction(single, merge(q, Dict{Symbol, Any}(:penalties => L1(1e-3), :sparseTrafo => "Wavelet"))) ≈
          byname
    # the number and the size are checked, with the reconstruction type in the message
    @test_throws "MultiEchoReconstruction reconstructs 2 images" reconstruction(single, merge(q,
      Dict{Symbol, Any}(:sparseTrafo => W())))
    @test_throws "give 2 sparsifying transforms" reconstruction(single, merge(q,
      Dict{Symbol, Any}(:sparseTrafo => [[W()]])))
    @test_throws DimensionMismatch reconstruction(single, merge(q,
      Dict{Symbol, Any}(:sparseTrafo => [[W(), WaveletOp(ComplexF64; shape = (N, 2N))]])))
    @test_throws "TV acts along named dimensions" reconstruction(single, merge(q,
      Dict{Symbol, Any}(:penalties => [TV(1e-3; dims = (:x, :y))], :sparseTrafo => "Wavelet")))
    @test_throws "nested vector" reconstruction(single, merge(q, Dict{Symbol, Any}(:sparseTrafo => [W(), W()])))
  end
end

@testset "Regressions" testRegressions()
