export SolverParameter, SolverParameters, LeastSquaresSolverParameter
export RegularizationParameters

"""
    SolverParameters <: AbstractMRIRecoParameters

Abstract base type for solver parameters in MRIReco. Subtypes define how linear solvers
are configured for iterative reconstruction.
"""
abstract type SolverParameters <: AbstractMRIRecoParameters end

"""
    RegularizationParameters{P, C, S} <: AbstractImageReconstructionParameters

The penalties and constraints of an iterative reconstruction, as terms of
[TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl), and the sparsifying transforms of
the penalties.

# Fields
* `penalties::P` - Penalties such as `L2(λ)`, `L1(λ)`, `TV(λ; dims = (:x, :y))` or `Transformed(W, L1(λ))`, as a
                   vector (default: `[L1(0.0)]`, which does not regularize), or a function `(S, reconSize) -> penalties`
                   that builds them for each subproblem (see below). A penalty that acts along named dimensions names
                   those of the unknown of a subproblem: `x` and `y`, `z` for three-dimensional data, and `echo` for
                   the reconstructions that solve for all echoes or basis functions at once.
* `constraints::C` - Constraints such as `PositiveProjection()` or `RealProjection()` (default: none)
* `sparseTrafo::S` - The sparsifying transform of the first penalty, or a vector with one entry per penalty: the
                     `i`-th penalty becomes `Transformed(W, penalty)` with the `i`-th transform `W`. An entry is
                     - a name, `"Wavelet"` (see [`SparseOp`](@ref)), built for each image and subproblem;
                     - a function `(S, reconSize) -> W` that builds the transform of one image of size `reconSize`
                       on the storage type `S`, called for each image and subproblem like a name;
                     - for the reconstructions of one image (`"standard"`, `"multiCoil"`), an operator on the image;
                     - a vector with one of these per image that the reconstruction solves for at once: one per echo
                       for `"multiEcho"` and `"multiCoilMultiEcho"`, one per basis function for
                       `"multiCoilMultiEchoSubspace"`, and one for the others. A vector for the first penalty alone
                       is therefore nested, `[[W1, W2]]`.
                     With `nothing` (the default), no penalty has a transform; `""`, `nothing` or a missing entry at
                     the end leaves a penalty without one. A vector of names and `""` can be saved with a plan. Penalties that act along named
                     dimensions (`TV`, `L21`, `LLR`, `PlugAndPlay`) take no transform. For an operator on the whole
                     unknown of a subproblem, with all echoes or basis functions, give `Transformed(W, L1(λ))` in
                     `penalties` instead.

# Operators and Parallel Subproblems
Subproblems that run in parallel (see the `scheduler` of the reconstruction) use the operators and penalties that are
given as objects as they are, so these have to be safe to use from several tasks at once. Many operators keep
buffers, `WaveletOp` for example, and are not. For those, give a function that builds them, which is called for each
subproblem, or run the subproblems one after another with `scheduler = :serial`. Names are built for each subproblem.
Operators given as objects are used on the device they are on; a function builds them for the storage type `S` of the
reconstruction, also on a GPU.

# Examples
```julia
# L1 of the wavelet coefficients
RegularizationParameters(penalties = [L1(1e-3)], sparseTrafo = "Wavelet")

# L1 of the wavelet coefficients and TV along x and y, nonnegative real values
RegularizationParameters(penalties = [L1(1e-3), TV(1e-4; dims = (:x, :y))], constraints = [PositiveProjection()],
                         sparseTrafo = ["Wavelet", ""])

# a Haar wavelet transform of your own, built for each image and subproblem
haar(S, reconSize) = WaveletOp(eltype(S); shape = reconSize, wt = wavelet(WT.haar), S)
RegularizationParameters(penalties = [L1(1e-3)], sparseTrafo = haar)

# a transform of your own for each of the two echoes of a multi-echo reconstruction
RegularizationParameters(penalties = [L1(1e-3)], sparseTrafo = [[W1, W2]])

# penalties built for each subproblem
RegularizationParameters(penalties = (S, reconSize) -> [Transformed(DCTOp(eltype(S); shape = reconSize, S), L1(1e-3))])
```
"""
@parameter struct RegularizationParameters{P, C <: AbstractVector, S} <: AbstractImageReconstructionParameters
  penalties::P = [L1(0.0)]
  constraints::C = []
  sparseTrafo::S = nothing
end

"""
    (params::RegularizationParameters)(algo, reconSize, n, S) -> penalties

The penalties of the reconstruction, each with its transform from `sparseTrafo` if it has one, built for the storage
type `S`. A transform acts on one image of size `reconSize`; for a reconstruction that solves for `n` images at once
(see `MRIReco.numimages`), it is a block-diagonal operator with one transform per image. Names and functions are called
for each image; the transforms are checked against the number and the size of the images.
"""
function (params::RegularizationParameters)(algo::Type{<:AbstractIterativeMRIRecoAlgorithm}, reconSize::NTuple, n::Int,
                                            S)
  penalties = buildpenalties(params.penalties, S, reconSize)
  entries = transformentries(params.sparseTrafo, length(penalties))
  return [isnothing(entry) ? q : Transformed(penaltytransform(q, entry, algo, n, reconSize, S), q)
          for (q, entry) in zip(penalties, entries)]
end

buildpenalties(penalties::AbstractVector, S, reconSize) = collect(penalties)
buildpenalties(penalties::Function, S, reconSize) = buildpenalties(penalties(S, reconSize), S, reconSize)
buildpenalties(penalty, S, reconSize) = [penalty]

# the transform entries of `numTerms` penalties, `nothing` for a penalty without a transform
function transformentries(sparseTrafo, numTerms::Int)
  entries = isnothing(sparseTrafo) ? [] : sparseTrafo isa AbstractVector ? collect(sparseTrafo) : [sparseTrafo]
  if length(entries) > numTerms
    throw(ArgumentError("$(length(entries)) sparsifying transforms for $numTerms penalties: `sparseTrafo` has one " *
                        "entry per penalty; the transforms of the images of one penalty are a nested vector, " *
                        "`[[W1, W2]]`"))
  end
  entries = vcat(entries, fill(nothing, numTerms - length(entries)))
  return [isnothing(entry) || entry in ("", "nothing", Symbol(""), :nothing) ? nothing : entry for entry in entries]
end

# penalties along named dimensions act on the image itself
const ImagePenalty = Union{TV, L21, LLR, PlugAndPlay}

# the transform of penalty `q`: one per image, each built separately if it is a name or a function, in a DiagOp if
# there are several images
function penaltytransform(q, entry, algo, n::Int, reconSize::NTuple, S)
  reco = nameof(algo)
  if q isa ImagePenalty
    throw(ArgumentError("$reco: the penalty $(nameof(typeof(q))) acts along named dimensions of the image and takes " *
                        "no sparsifying transform; leave its entry of `sparseTrafo` empty"))
  end
  # names and functions build one transform per image, an operator is the transform of one image
  entries = entry isa AbstractVector ? entry :
            entry isa Union{AbstractString, Symbol, Function} ? fill(entry, n) : [entry]
  if length(entries) != n
    throw(ArgumentError("$reco reconstructs $n image$(n == 1 ? "" : "s") at once" *
                        (n == 1 ? "" : " (one per echo or basis function)") * ": give $n sparsifying " *
                        "transform$(n == 1 ? "" : "s") for the penalty, one per image, not $(length(entries))"))
  end
  ops = [imagetransform(e, reconSize, S) for e in entries]
  for (k, op) in enumerate(ops)
    if size(op, 2) != prod(reconSize)
      throw(DimensionMismatch("sparsifying transform $k of $reco acts on $(size(op, 2)) values, but an image of " *
                              "size $reconSize has $(prod(reconSize))"))
    end
  end
  return n == 1 ? only(ops) : DiagOp(ops...)
end

# the transform of one image
imagetransform(name::Union{AbstractString, Symbol}, reconSize, S) = SparseOp(eltype(S), String(name), reconSize; S)
imagetransform(build::Function, reconSize, S) = build(S, reconSize)
imagetransform(op, reconSize, S) = op

"""
    numimages(algo, acqData) -> Int

The number of images of size `reconSize` in the unknown of a subproblem of `algo`: 1 for the reconstructions that
solve for one image, the number of contrasts or basis functions for those that solve for all at once. A sparsifying
transform acts on each of them.
"""
numimages(::AbstractIterativeMRIRecoAlgorithm, ::AcquisitionData) = 1

"""
    LeastSquaresSolverParameter{SL, R, T} <: SolverParameters

The solver of an iterative reconstruction, its options and its [`RegularizationParameters`](@ref).

# Type Parameters
* `SL` - Solver: a solver type of RegularizedLeastSquares.jl, such as `ADMM`, `CGNR`, `FISTA`, `POGM`, `OptISTA` or
         `SplitBregman`, or a solver spec type of TomographicProblems.jl, such as `FISTASpec`
* `R` - RegularizationParameters type
* `T` - Floating-point type of `rho` and the tolerances

# Fields
Except for `solver` and `regParams`, a field is an option of the solver of the same name. Options that are `nothing`
and options the solver does not have are left out, and the solver uses its own default, see
[`TomographicProblems.solverspec`](https://github.com/JuliaImageRecon/TomographicProblems.jl).
* `solver::Type{SL}` - Solver (default: `ADMM`)
* `regParams::R` - Penalties, constraints and transforms (default: `RegularizationParameters()`)
* `normalizeReg::AbstractRegularizationNormalization` - Scaling of the weights λ of the penalties:
  `NoNormalization()`, `MeasurementBasedNormalization()` or `SystemMatrixBasedNormalization()`
  (default: `NoNormalization()`)
* `iterations::Int` - Maximum iterations; for SplitBregman, the outer iterations (default: 30)
* `rho::Union{T, Nothing}` - Penalty parameter of ADMM and SplitBregman, step size of FISTA, POGM and OptISTA
  (default: `nothing`, the solver's default)
* `iterationsInner::Union{Int, Nothing}` - Inner iterations of SplitBregman
* `iterationsCG::Union{Int, Nothing}` - CG iterations of ADMM and SplitBregman
* `absTol::Union{T, Nothing}` - Absolute tolerance of ADMM and SplitBregman
* `relTol::Union{T, Nothing}` - Relative tolerance
* `tolInner::Union{T, Nothing}` - Tolerance of the CG iterations of ADMM and SplitBregman
* `verbose::Bool` - Print the iterations of the solvers that support it (default: `false`)
* `restart::Union{Symbol, Nothing}` - Restart of FISTA and POGM: `:none` or `:gradient`
* `vary_rho::Union{Symbol, Nothing}` - Adaptation of `rho` in ADMM: `:none`, `:balance` or `:PnP`

# Examples
```julia
params = LeastSquaresSolverParameter(solver = FISTA, iterations = 100,
  regParams = RegularizationParameters(penalties = [L1(1e-3)], sparseTrafo = "Wavelet"))

params = LeastSquaresSolverParameter(solver = ADMM, rho = 1e-1,
  regParams = RegularizationParameters(penalties = [L1(1e-3), L2(1e-4)], sparseTrafo = ["Wavelet", ""]))
```
"""
@parameter constructor = false struct LeastSquaresSolverParameter{SL, R <: RegularizationParameters,
                                                                  T <: AbstractFloat} <: SolverParameters
  solver::Type{SL}
  regParams::R
  normalizeReg::AbstractRegularizationNormalization
  iterations::Int
  rho::Union{T, Nothing}
  iterationsInner::Union{Int, Nothing}
  iterationsCG::Union{Int, Nothing}
  absTol::Union{T, Nothing}
  relTol::Union{T, Nothing}
  tolInner::Union{T, Nothing}
  verbose::Bool
  restart::Union{Symbol, Nothing}
  vary_rho::Union{Symbol, Nothing}

  @validate begin
    @assert iterations > 0 "iterations must be positive"
    @assert isnothing(rho) || rho >= 0 "rho must be positive"
    @assert isnothing(iterationsInner) || iterationsInner > 0 "iterationsInner must be positive"
    @assert isnothing(iterationsCG) || iterationsCG > 0 "iterationsCG must be positive"
    @assert isnothing(absTol) || absTol > 0 "absTol must be positive"
    @assert isnothing(relTol) || relTol > 0 "relTol must be positive"
    @assert isnothing(tolInner) || tolInner > 0 "tolInner must be positive"
    @assert isnothing(restart) || restart in (:none, :gradient) "restart must be :none or :gradient"
    @assert isnothing(vary_rho) || vary_rho in (:none, :balance, :PnP) "vary_rho must be :none, :balance, or :PnP"
  end
end
function LeastSquaresSolverParameter(;
    solver::Type{SL} = ADMM,
    regParams::R = RegularizationParameters(),
    normalizeReg::AbstractRegularizationNormalization = NoNormalization(),
    iterations::Int = 30,
    rho = nothing,
    iterationsInner::Union{Int, Nothing} = nothing,
    iterationsCG::Union{Int, Nothing} = nothing,
    absTol = nothing,
    relTol = nothing,
    tolInner = nothing,
    verbose::Bool = false,
    restart::Union{Symbol, Nothing} = nothing,
    vary_rho::Union{Symbol, Nothing} = nothing
) where {SL, R <: RegularizationParameters}
  # the floating-point type of the given values, Float64 if none is given
  given = filter(!isnothing, (rho, absTol, relTol, tolInner))
  T = isempty(given) ? Float64 : float(promote_type(typeof.(given)...))
  convertT(x) = isnothing(x) ? nothing : T(x)
  params = LeastSquaresSolverParameter{SL, R, T}(
    solver, regParams, normalizeReg, iterations, convertT(rho),
    iterationsInner, iterationsCG, convertT(absTol), convertT(relTol), convertT(tolInner),
    verbose, restart, vary_rho
  )
  validate!(params)
  return params
end

"""
    (params::LeastSquaresSolverParameter)(algo, reconSize, n) -> (spec, penalties, constraints)

The solver spec of TomographicProblems.jl with the options of `params`, and the penalties and constraints of
`regParams` for `n` images of size `reconSize`. The penalties are a function of the TomographicProblems context, which
builds them, with their transforms, for each subproblem and its storage: a transform such as the wavelet transform keeps
buffers and must not be shared by subproblems that run in parallel.
"""
function (params::LeastSquaresSolverParameter{SL})(algo::Type{<:AbstractIterativeMRIRecoAlgorithm}, reconSize::NTuple,
                                                   n::Int) where SL
  spec = TomographicProblems.solverspec(SL; params.normalizeReg, params.iterations, params.rho,
                                        params.iterationsInner, params.iterationsCG, params.absTol, params.relTol,
                                        params.tolInner, params.verbose, params.restart, params.vary_rho)
  penalties = ctx -> params.regParams(algo, reconSize, n, storage(ctx))
  return spec, penalties, collect(params.regParams.constraints)
end
