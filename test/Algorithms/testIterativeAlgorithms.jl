# Minimal algorithms for the shared run of the iterative reconstructions, which track the calls of their methods. The
# second one states the same problem, without dimensions that run in parallel.
for T in (:TestAlgorithm, :TestSerialAlgorithm)
  @eval @reconstruction struct $T <: AbstractIterativeMRIRecoAlgorithm
    reconSize::Union{Nothing, NTuple{2, Int}} = nothing
    arrayType::Type = Array
    scheduler::Any = nothing
    loop_called::Ref{Int} = Ref(0)
    finalize_called::Ref{Bool} = Ref(false)
    captured_reconSize::Ref{Any} = Ref{Any}(nothing)
    lock::ReentrantLock = ReentrantLock()
    solverParams::LeastSquaresSolverParameter = LeastSquaresSolverParameter(solver = CGNRSpec(iterations = 3),
      regParams = RegularizationParameters(penalties = [L2(1e-3)]))
  end
end
MRIReco.paralleldims(::TestSerialAlgorithm, ::MRIReco.MultiSlice) = ()

function MRIReco.iterativeProblem(algo::Union{TestAlgorithm, TestSerialAlgorithm}, acqData::AcquisitionData,
                                  ::MRIReco.MultiSlice, reconSize::NTuple)
  algo.captured_reconSize[] = reconSize
  n = prod(reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    lock(() -> algo.loop_called[] += 1, algo.lock)
    S = @storage
    DataTerm(A = Diagonal(S(ones(ComplexF64, n))), b = S(fill(ComplexF64(repetition + z), n)))
  end
  return MRIReco.iterativeDomain(acqData, reconSize), subproblems
end

function MRIReco.postprocess(algo::Union{TestAlgorithm, TestSerialAlgorithm}, acqData::AcquisitionData,
                             image::MRIReco.Tomograms.AbstractTomogram)
  algo.finalize_called[] = true
  return image
end

@testset "Iterative Algorithms" begin
  N = 32
  simParams = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian", :numProfiles => N,
                                :numSamplingPerProfile => N)
  acqData = simulation(shepp_logan(N), simParams)
  numSl = numSlices(acqData)
  numRep = numRepetitions(acqData)
  shape = encodingSize(acqData)

  for sched in [nothing, :serial, :dynamic, MRIReco.OhMyThreads.SerialScheduler(),
                MRIReco.OhMyThreads.DynamicScheduler()]
    @testset "Scheduler: $sched" begin
      algo = TestAlgorithm(; scheduler = sched)
      result = reconstruct(algo, acqData)

      # the size of the data without a reconSize, one subproblem per slice and repetition, the post-processing
      @test algo.captured_reconSize[] == shape
      @test algo.loop_called[] == numRep * numSl
      @test algo.finalize_called[]

      # the image on the domain x, y, z, echo, coil, repetition
      @test size(result, 6) == numRep
      @test parent(result)[1, 1, 1, 1, 1, 1] ≈ 2 / (1 + 1e-3)
    end
  end

  @testset "no dimensions in parallel" begin
    algo = TestSerialAlgorithm()
    result = reconstruct(algo, acqData)
    @test algo.loop_called[] == numRep * numSl
    @test result ≈ reconstruct(TestAlgorithm(), acqData)
  end

  @testset "reconSize" begin
    algo = TestAlgorithm(; reconSize = (16, 16))
    reconstruct(algo, acqData)
    @test algo.captured_reconSize[] == (16, 16)
  end
end
