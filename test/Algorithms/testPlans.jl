# Plan files: the plans of the reconstruction types, their registry, and the values that plan files hold

using MRIReco.TomographicProblems: PenaltyTerm, ConstraintTerm

const PLAN_NAMES = ["direct", "standard", "multiEcho", "multiCoil", "multiCoilMultiEcho", "multiCoilMultiEchoSubspace"]

# every value is saved, loaded with its exact type and saved again to the same file
function planroundtrip(plan)
  text = sprint(io -> savePlan(io, plan, MRI()))
  loaded = loadPlan(IOBuffer(text), MRI())
  @test sprint(io -> savePlan(io, loaded, MRI())) == text
  return loaded
end

struct OwnMRI <: AbstractMRIModality end

@testset "Plans" begin
  @testset "registry" begin
    @test issubset(PLAN_NAMES, MRIRecoPlans())
    @test testplans(MRI())
    @test_throws ArgumentError MRIRecoPlan("nonexistent")
    # a folder of plans of one's own is searched first
    mktempdir() do dir
      cp(joinpath(pkgdir(MRIReco), "reconstructions", "standard.toml"), joinpath(dir, "ownstandard.toml"))
      addplans!(MRI(), dir)
      @test first(MRIRecoPlans()) == "ownstandard"
      @test MRIRecoPlan("ownstandard") isa RecoPlan{<:StandardReconstruction}
      # the shorthands for forms
      form = RecoForm(MRIRecoPlan("standard"), [FormEntry(:iterations, "solverParams.solver.iterations")]; label = "Own")
      saveForm(joinpath(dir, "ownform.toml"), form, MRI())
      @test "ownform" in getproperty.(MRIRecoForms(), :name)
      @test MRIRecoForm("ownform"; iterations = 3).iterations == 3
      filter!(!=(normpath(dir)), AbstractImageReconstruction.registry(MRI()).paths)
    end
    # the version of the parameters, not of a package: the same for modalities of other packages
    @test AbstractImageReconstruction.planversion(OwnMRI()) == AbstractImageReconstruction.planversion(MRI()) == v"0.1"
  end

  @testset "values saved and loaded" begin
    for name in PLAN_NAMES, reconSize in ((16, 16), (8, 16, 16))
      @test planroundtrip(MRIRecoPlan(name; reconSize)).reconSize === reconSize
    end
    penalties = PenaltyTerm[L1(1e-3), L2(0.1), TV(1f-4; dims = (:x, :y))]
    constraints = ConstraintTerm[PositiveProjection(), RealProjection()]
    for normalizeReg in (NoNormalization(), MeasurementBasedNormalization(), SystemMatrixBasedNormalization()),
        sparseTrafo in (nothing, "Wavelet", ["Wavelet", "", ""])
      solver = FISTASpec(; iterations = 7, rho = 0.5, restart = :gradient, normalizeReg)
      loaded = planroundtrip(MRIRecoPlan("standard"; penalties, constraints, solver, sparseTrafo, scheduler = :serial))
      params = loaded.solverParams
      @test map(typeof, params.regParams.penalties) == map(typeof, penalties) && params.regParams.penalties == penalties
      @test params.regParams.constraints == constraints && params.regParams.sparseTrafo == sparseTrafo
      @test build(params.solver) === solver && loaded.scheduler === :serial
    end
  end

  @testset "a loaded plan gives the same image" begin
    N = 16
    acqData = simulation(shepp_logan(N), Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian",
                                                           :numProfiles => N, :numSamplingPerProfile => N))
    plan = MRIRecoPlan("standard"; reconSize = (N, N), solver = CGNRSpec(iterations = 5), penalties = [L2(1e-3)])
    image = reconstruct(build(plan), acqData)
    @test reconstruct(build(planroundtrip(plan)), acqData) ≈ image
    # the plan of an algorithm holds the defaults as well
    @test reconstruct(build(planroundtrip(toPlan(build(plan)))), acqData) ≈ image
    # by name, also with the plan kept between calls
    settings = (; reconSize = (N, N), solver = "CGNR", penalties = [L2(1e-3)], iterations = 5)
    @test reconstruct("standard", acqData; settings...) ≈ image
    @test reconstruct("standard", acqData; settings...) ≈ image
  end

  @testset "forms" begin
    @test sort(getproperty.(MRIRecoForms(), :name)) == sort(PLAN_NAMES)
    form = MRIRecoForm("multiCoil"; solver = "FISTA", rho = 0.5, enforcePositive = true, weighting = "uniform")
    @test form.iterations == 30
    maps = ones(ComplexF64, 4, 4, 1, 2)
    form.senseMaps = maps
    algo = build(form)
    @test algo.solverParams.solver == FISTASpec(; iterations = 30, rho = 0.5)
    @test algo.solverParams.regParams.constraints == ConstraintParameters(; enforcePositive = true)
    @test algo.weightingParams isa UniformWeightingParameters && algo.coilParams.senseMaps === maps
    # a solver of another choice, as a type, and penalties that are not a list
    @test_throws "must be one of" MRIRecoForm("standard"; solver = "fista2")
    @test_throws "Did you mean FISTASpec(...)" MRIRecoForm("standard"; solver = FISTASpec)
    @test_throws "must be a list" MRIRecoForm("standard"; penalties = L1(0.1))
    @test occursin("SplitBregman", sprint(show, MIME("text/plain"), MRIReco.help("standard", :solver)))
  end

  @testset "subspace needs a basis" begin
    @test_throws "requires SubspaceEncodingParameters" MultiCoilMultiEchoSubspaceReconstruction(;
      encodingParams = EncodingParameters(), solverParams = LeastSquaresSolverParameter(),
      weightingParams = UniformWeightingParameters(),
      coilParams = CoilParameters(; senseMaps = ones(ComplexF64, 4, 4, 1, 1)))
  end
end
