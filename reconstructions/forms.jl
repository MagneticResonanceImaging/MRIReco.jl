# Writes the forms of the plans in this folder: `julia --project reconstructions/forms.jl`. The plans stay as they are in the
# files. Settings without a help text take the docstring of their parameter.
using MRIReco

sub(plan, entries...; help = nothing) = RecoForm(plan, collect(FormEntry, entries); help)

solverplan(T; options...) = RecoPlan(T; iterations = 30, normalizeReg = NoNormalization(), options...)

# The settings of the solvers with their usual texts. `setting(name; label, help, ...)` changes them for one solver.
const ADVANCED = "Advanced solver options"
const SETTINGS = (
  iterations = (label = "Iterations", limits = (1, 10000), group = "Solver"),
  rho = (label = "Step size", group = "Solver"),
  restart = (label = "Restart", group = "Solver", choices = ["none" => :none, "gradient" => :gradient]),
  iterationsInner = (label = "Inner iterations", limits = (1, 1000), group = "Solver"),
  iterationsCG = (label = "Inner CG iterations", limits = (1, 1000), group = "Solver"),
  # not SystemMatrixBasedNormalization, which needs the rows of the operator
  normalizeReg = (label = "Penalty scaling", group = ADVANCED,
                  choices = ["none" => NoNormalization(), "measurement" => MeasurementBasedNormalization()]),
  vary_rho = (label = "Penalty adaptation", group = ADVANCED, choices = ["none" => :none, "balance" => :balance, "PnP" => :PnP]),
  theta = (label = "Acceleration start", group = ADVANCED),
  sigma_fac = (label = "Momentum factor", limits = (0, 1), group = ADVANCED),
  relTol = (label = "Relative tolerance", group = ADVANCED),
  absTol = (label = "Absolute tolerance", group = ADVANCED),
  tolInner = (label = "Inner CG tolerance", group = ADVANCED))
setting(name; texts...) = FormEntry(name; SETTINGS[name]..., texts...)
settings(names...) = [setting(name) for name in names]

function solver(plan)
  plan.solverParams.solver = solverplan(ADMMSpec; vary_rho = :none)
  penalty = setting(:rho; label = "Penalty parameter")
  tolerances = settings(:relTol, :absTol, :tolInner)
  FormEntry(:solver, "solverParams.solver"; label = "Solver", group = "Solver", choices = [
    "ADMM" => sub(plan.solverParams.solver, setting(:iterations), penalty,
      settings(:iterationsCG, :normalizeReg, :vary_rho)..., tolerances...;
      help = "Splits the problem, for several penalties and transforms."),
    "SplitBregman" => sub(solverplan(SplitBregmanSpec), settings(:iterations, :iterationsInner)..., penalty,
      settings(:iterationsCG, :normalizeReg)..., tolerances...;
      help = "Splits the problem like ADMM, with an additional loop."),
    "CGNR" => sub(solverplan(CGNRSpec), settings(:iterations, :normalizeReg, :relTol)...;
      help = "Conjugate gradients, fast without penalties. Takes only L2 penalties."),
    "FISTA" => sub(solverplan(FISTASpec; restart = :none),
      settings(:iterations, :rho, :restart, :normalizeReg, :theta, :relTol)...;
      help = "Accelerated gradient steps, for one penalty."),
    "OptISTA" => sub(solverplan(OptISTASpec), settings(:iterations, :rho, :normalizeReg, :theta, :relTol)...;
      help = "A variant of FISTA with optimized steps."),
    "POGM" => sub(solverplan(POGMSpec; restart = :none),
      settings(:iterations, :rho, :restart, :normalizeReg, :theta, :sigma_fac, :relTol)...;
      help = "A variant of FISTA that often needs fewer iterations.")])
end
regularization() = [
  FormEntry(:penalties, "solverParams.regParams.penalties"; label = "Penalties", group = "Regularization"),
  FormEntry(:sparseTrafo, "solverParams.regParams.sparseTrafo"; label = "Sparsifying transform", group = "Regularization",
            help = "The transform in which the image has few large values, such as `\"Wavelet\"`, for the first penalty or as a " *
                   "list with one per penalty."),
  FormEntry(:enforcePositive, "solverParams.regParams.constraints.enforcePositive"; label = "Positive values",
            group = "Regularization"),
  FormEntry(:enforceReal, "solverParams.regParams.constraints.enforceReal"; label = "Real values", group = "Regularization")]
imagesize() = FormEntry(:reconSize; label = "Image size", unit = "voxels", group = "Image")
device() = FormEntry(:arrayType; label = "Device", group = "Computation")
scheduler() = FormEntry(:scheduler; label = "Scheduler", group = "Computation")
correction(path) = FormEntry(:correctionMap, path; label = "Correction map", group = "Encoding")
function encoding(path)
  nfft, approximation = "Advanced encoding options", "Encoding"
  [correction("$path.correctionMap"),
   FormEntry(:method, "$path.method"; label = "Approximation", group = approximation,
             choices = ["nfft" => "nfft", "leastsquare" => "leastsquare", "hist" => "hist", "svd" => "svd"]),
   FormEntry(:K, "$path.K"; label = "Terms of the approximation", group = approximation),
   FormEntry(:K_tol, "$path.K_tol"; label = "Tolerance of the approximation", group = nfft),
   FormEntry(:toeplitz, "$path.toeplitz"; label = "Toeplitz approach", group = nfft),
   FormEntry(:oversamplingFactor, "$path.oversamplingFactor"; label = "NFFT oversampling", group = nfft),
   FormEntry(:kernelSize, "$path.kernelSize"; label = "NFFT kernel size", group = nfft)]
end
weighting(plan) = FormEntry(:weighting, "weightingParams"; label = "Weights", group = "Weights",
  help = "The weights of the samples in the comparison of the image with the data.", choices = [
  "density" => sub(plan.weightingParams; help = "Less weight for samples in densely sampled parts of the k-space."),
  "uniform" => sub(RecoPlan(UniformWeightingParameters); help = "All samples have the same weight."),
  "custom" => sub(RecoPlan(CustomWeightingParameters), FormEntry(:weights; label = "Sample weights");
    help = "Weights of your own.")])
coils() = [
  FormEntry(:senseMaps, "coilParams.senseMaps"; label = "Coil sensitivities", group = "Coils"),
  FormEntry(:noiseData, "coilParams.noiseData"; label = "Noise measurement", group = "Coils")]

direct(plan) = [imagesize(), correction("cmap"), device()]
function iterative(plan; start = FormEntry[], path = "encodingParams")
  [start; imagesize(); solver(plan); regularization(); weighting(plan); encoding(path); scheduler(); device()]
end
multicoil(plan) = iterative(plan; start = coils())
basis() = FormEntry(:basis, "encodingParams.basis"; label = "Temporal basis", group = "Encoding")
subspace(plan) = iterative(plan; start = [coils(); basis()], path = "encodingParams.inner")

TEXTS = Dict(
  "direct" => (direct, "Direct reconstruction", "Fast reconstruction of fully sampled data in one pass, one image per coil and echo."),
  "standard" => (iterative, "Iterative reconstruction", "Fits one image per coil and echo to its data."),
  "multiEcho" => (iterative, "Multi-echo reconstruction", "Fits the images of all echoes together, one series per coil."),
  "multiCoil" => (multicoil, "Multi-coil reconstruction", "Fits one image per echo to the data of all coils (SENSE)."),
  "multiCoilMultiEcho" => (multicoil, "Multi-coil multi-echo reconstruction",
                           "Fits the images of all echoes together to the data of all coils."),
  "multiCoilMultiEchoSubspace" => (subspace, "Subspace reconstruction",
                                   "Fits the coefficients of a temporal basis to the data of all coils and echoes."))
for (name, (entries, label, help)) in TEXTS
  file = joinpath(@__DIR__, "$name.toml")
  plan = loadPlan(file, MRI())
  saveForm(file, RecoForm(plan, entries(plan); label, help), MRI())
end
