# Changelog

## Unreleased

### Breaking changes
- `reconstruct(name, acqData; ...)` replaces `reconstruction(acqData, params)`. The old function still works with a warning in this release: it passes the entries of `params` on as keywords, so they need the new names and values:

  | Old | New |
  |:----|:----|
  | `params[:reco] = "multiCoil"` | the first argument, `reconstruct("multiCoil", acqData; ...)` |
  | `:solver => ADMM`, `:solver => CGNR` | `solver = "ADMM"`, `solver = "CGNR"`, or `solver = CGNRSpec(iterations = 20)` |
  | `:reg => L1Regularization(λ)`, `:reg => TVRegularization(λ; shape)` | `penalties = [L1(λ)]`, `penalties = [TV(λ; dims = (:x, :y))]` |
  | `:reg` with `PositiveRegularization()`, `RealRegularization()` | `enforcePositive = true`, `enforceReal = true` |
  | `:normalizeReg => MeasurementBasedNormalization()` | `normalizeReg = "measurement"` |
  | `:vary_rho => :balance`, `:restart => :gradient` | `vary_rho = "balance"`, `restart = "gradient"` |
  | `:sparseTrafo => "nothing"` | leave it out |
  | `:densityWeighting => false` | `weighting = "uniform"` |
  | `:weights => weights` | `weighting = "custom", weights = weights` |
  | `:encodingOps => ops` | `encodingParams = CustomEncodingParameters(encodingOps = ops)` |
  | `:cmap => map` of the direct reconstruction | `correctionMap = map` |

- a penalty weight means the same for every solver, `L2(λ)` is `λ/2 ‖x‖²` and `L1(λ)` is `λ ‖x‖₁`: use half the previous weight of all penalties except `L2` for ADMM, and twice the previous weight of `L2` for FISTA, OptISTA, POGM and SplitBregman
- without a value, `rho` is the default of the solver: 0.1 for ADMM and SplitBregman, and a step size computed from the operator for FISTA, POGM and OptISTA; it was 0.05
- the reconstructions return a `Tomogram` of Tomograms.jl instead of an `AxisArray`; `parent(image)` is the array
- removed `defaultRecoParams` and `reconstruction` with a file name

### New features
- forms with the most common settings of each reconstruction: `MRIRecoForms()`, `MRIRecoForm(name)`, and `MRIReco.help(name)` to describe them
- a wrong value gives an error that names the setting, and an unknown setting a warning
- iterative reconstructions with several penalties, such as `TV` and `LLR` along chosen dimensions including the echoes, with sparsifying transforms per penalty, and with solvers and penalties of your own
- reconstructions can be configured and saved as plans of AbstractImageReconstruction.jl, and their steps replaced by your own
