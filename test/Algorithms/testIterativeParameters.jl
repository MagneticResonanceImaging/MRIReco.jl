"""
Minimal test algorithm for the shared run method of the iterative reconstructions.
"""
@reconstruction mutable struct TestAlgorithm{P} <: AbstractIterativeMRIRecoAlgorithm
  @parameter parameter::P
end

# the same problem, without dimensions that run in parallel
@reconstruction mutable struct TestSerialAlgorithm{P} <: AbstractIterativeMRIRecoAlgorithm
  @parameter parameter::P
end
MRIReco.paralleldims(::TestSerialAlgorithm, ::MRIReco.MultiSlice) = ()

"""
Minimal test parameters that track their calls.
"""
@parameter struct TestIterativeParameters <: AbstractIterativeRecoParameters
  reconSize::Union{Nothing, NTuple{2, Int}} = nothing
  arrayType::Type = Array
  scheduler::Any = nothing
  loop_called::Ref{Int} = Ref(0)
  finalize_called::Ref{Bool} = Ref(false)
  captured_reconSize::Ref{Any} = Ref(nothing)
  lock::ReentrantLock = ReentrantLock()
  solverParams::LeastSquaresSolverParameter = LeastSquaresSolverParameter(solver = CGNR, iterations = 3,
    regParams = RegularizationParameters(penalties = [L2(1e-3)]))
end

function (params::TestIterativeParameters)(algo::Union{TestAlgorithm, TestSerialAlgorithm}, acqData::AcquisitionData,
                                           ::MRIReco.MultiSlice, reconSize::NTuple)
  params.captured_reconSize[] = reconSize
  n = prod(reconSize)
  subproblems = @separable begin
    @separate repetition in 1:numRepetitions(acqData)
    @separate z in 1:numSlices(acqData)
    lock(() -> params.loop_called[] += 1, params.lock)
    S = @storage
    DataTerm(A = Diagonal(S(ones(ComplexF64, n))), b = S(fill(ComplexF64(repetition + z), n)))
  end
  return MRIReco.iterativeDomain(acqData, reconSize), subproblems
end

function (params::TestIterativeParameters)(algo::Union{TestAlgorithm, TestSerialAlgorithm}, acqData::AcquisitionData,
                                           image::MRIReco.Tomograms.AbstractTomogram)
  params.finalize_called[] = true
  return image
end

@testset "Iterative Parameters" begin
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
      params = TestIterativeParameters(; scheduler = sched)
      result = reconstruct(TestAlgorithm(params), acqData)

      # the size of the data without a reconSize, one subproblem per slice and repetition, the post-processing
      @test params.captured_reconSize[] == shape
      @test params.loop_called[] == numRep * numSl
      @test params.finalize_called[]

      # the image on the domain x, y, z, echo, coil, repetition
      @test size(result, 6) == numRep
      @test parent(result)[1, 1, 1, 1, 1, 1] ≈ 2 / (1 + 1e-3)
    end
  end

  @testset "no dimensions in parallel" begin
    params = TestIterativeParameters()
    result = reconstruct(TestSerialAlgorithm(params), acqData)
    @test params.loop_called[] == numRep * numSl
    @test result ≈ reconstruct(TestAlgorithm(TestIterativeParameters()), acqData)
  end

  @testset "reconSize" begin
    params = TestIterativeParameters(; reconSize = (16, 16))
    reconstruct(TestAlgorithm(params), acqData)
    @test params.captured_reconSize[] == (16, 16)
  end
end
