export AbstractPenaltyParameters, AbstractConstraintParameters
"""
    AbstractPenaltyParameters <: AbstractMRIRecoParameters

Supertype of penalties that are built for each subproblem, instead of the list in [`RegularizationParameters`](@ref), such
as a penalty of a transform of your own. A subtype implements

    (params)(algoT, reconSize::NTuple, ctx::Context) -> penalties

for an algorithm type `algoT <: AbstractIterativeMRIRecoAlgorithm`, and returns the list of penalties for images of size
`reconSize`. Operators in it are built for the storage type `storage(ctx)` of the `Context` of TomographicProblems.jl.
"""
abstract type AbstractPenaltyParameters <: AbstractMRIRecoParameters end

"""
    AbstractConstraintParameters <: AbstractMRIRecoParameters

Supertype of constraints that are built for each subproblem, like [`AbstractPenaltyParameters`](@ref) with the same
method.
"""
abstract type AbstractConstraintParameters <: AbstractMRIRecoParameters end

export ConstraintParameters
"""
    ConstraintParameters(; enforceReal = false, enforcePositive = false)

The usual constraints of an image: real values, and with `enforcePositive`, which includes `enforceReal`, values that are not
negative.
"""
@parameter struct ConstraintParameters <: AbstractConstraintParameters
  "For images without a phase. Sets the imaginary part to zero."
  enforceReal::Bool = false
  "For images without a phase and without negative values. Positive values are always real."
  enforcePositive::Bool = false
end
(params::ConstraintParameters)(::Type{<:AbstractIterativeMRIRecoAlgorithm}, reconSize::NTuple, ctx::Context) =
  params.enforcePositive ? [PositiveProjection()] : params.enforceReal ? [RealProjection()] : AbstractConstraint[]

export RegularizationParameters
"""
    RegularizationParameters(; penalties = AbstractPenalty[], constraints = ConstraintParameters(), sparseTrafo = nothing)

The penalties and constraints of an iterative reconstruction, and the sparsifying transforms of the penalties.

`penalties` is a list of terms of [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl) such as
`L2(λ)`, `L1(λ)`, `TV(λ; dims = (:x, :y))` or `Transformed(W, L1(λ))`, or an [`AbstractPenaltyParameters`](@ref) that builds
the list. A penalty that acts along named dimensions names those of the unknown of a subproblem: `x` and `y`, `z` for
three-dimensional data, and `echo` for the reconstructions that solve for all echoes or basis functions at once.
`constraints` are the [`ConstraintParameters`](@ref), other [`AbstractConstraintParameters`](@ref), or a list such as
`[PositiveProjection()]`.

`sparseTrafo` is the sparsifying transform of the first penalty, or a vector with one entry per penalty: the `i`-th penalty
becomes `Transformed(W, penalty)` with the `i`-th transform `W`. An entry is
- a name, `"Wavelet"` (see [`SparseOp`](@ref)), built for each image and subproblem;
- a function `(S, reconSize) -> W` that builds the transform of one image of size `reconSize` on the storage type `S`,
  called for each image and subproblem like a name;
- for the reconstructions of one image (`"standard"`, `"multiCoil"`), an operator on the image;
- a vector with one of these per image that the reconstruction solves for at once: one per echo for `"multiEcho"` and
  `"multiCoilMultiEcho"`, one per basis function for `"multiCoilMultiEchoSubspace"`, and one for the others. A vector for
  the first penalty alone is therefore nested, `[[W1, W2]]`.
`""`, `nothing` or a missing entry at the end leaves a penalty without a transform. Penalties that act along named dimensions
(`TV`, `L21`, `LLR`, `PlugAndPlay`) take no transform. For an operator on the whole unknown of a subproblem, with all echoes or
basis functions, give `Transformed(W, L1(λ))` in `penalties` instead.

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
RegularizationParameters(penalties = [L1(1e-3), TV(1e-4; dims = (:x, :y))], sparseTrafo = ["Wavelet", ""],
                         constraints = ConstraintParameters(enforcePositive = true))

# a Haar wavelet transform of your own, built for each image and subproblem
haar(S, reconSize) = WaveletOp(eltype(S); shape = reconSize, wt = wavelet(WT.haar), S)
RegularizationParameters(penalties = [L1(1e-3)], sparseTrafo = haar)

# a transform of your own for each of the two echoes of a multi-echo reconstruction
RegularizationParameters(penalties = [L1(1e-3)], sparseTrafo = [[W1, W2]])
```
"""
@parameter struct RegularizationParameters{P <: Union{Vector{<:PenaltyTerm}, AbstractPenaltyParameters},
                                           C <: Union{Vector{<:ConstraintTerm}, AbstractConstraintParameters}, S} <:
                  AbstractMRIRecoParameters
  "Knowledge about the image, such as `[TV(0.01)]` for few edges. Larger numbers give a smoother image with less noise."
  penalties::P = AbstractPenalty[]
  "What the image must satisfy."
  constraints::C = ConstraintParameters()
  "The transform in which the image has few large values, for the first penalty or as a list with one per penalty."
  sparseTrafo::S = nothing
end

# The terms of a list, or those that parameters build for the context of a subproblem
regularizers(terms::Vector, algoT, reconSize, ctx) = terms
regularizers(params, algoT, reconSize, ctx) = params(algoT, reconSize, ctx)

"""
    (params::RegularizationParameters)(algo, reconSize, n, ctx::Context) -> penalties

The penalties of a subproblem, each with its transform from `sparseTrafo` if it has one, built for the `Context` of
TomographicProblems.jl. A transform acts on one image of size `reconSize`; for a reconstruction that solves for
`n` images at once (see `MRIReco.numimages`), it is a block-diagonal operator with one transform per image. Names and
functions are called for each image; the transforms are checked against the number and the size of the images.
"""
function (params::RegularizationParameters)(algo::Type{<:AbstractIterativeMRIRecoAlgorithm}, reconSize::NTuple, n::Int,
                                            ctx::Context)
  penalties = regularizers(params.penalties, algo, reconSize, ctx)
  entries = transformentries(params.sparseTrafo, length(penalties))
  return [isnothing(entry) ? q : Transformed(penaltytransform(q, entry, algo, n, reconSize, storage(ctx)), q)
          for (q, entry) in zip(penalties, entries)]
end

# the transform entries of `numTerms` penalties, `nothing` for a penalty without a transform
function transformentries(sparseTrafo, numTerms::Int)
  entries = isnothing(sparseTrafo) ? [] : sparseTrafo isa AbstractVector ? collect(sparseTrafo) : [sparseTrafo]
  if length(entries) > numTerms
    throw(ArgumentError("$(length(entries)) sparsifying transforms for $numTerms penalties: `sparseTrafo` has one " *
                        "entry per penalty; the transforms of the images of one penalty are a nested vector, " *
                        "`[[W1, W2]]`"))
  end
  entries = vcat(entries, fill(nothing, numTerms - length(entries)))
  return [entry == "" ? nothing : entry for entry in entries]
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
            entry isa Union{AbstractString, Function} ? fill(entry, n) : [entry]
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
imagetransform(name::AbstractString, reconSize, S) = SparseOp(eltype(S), String(name), reconSize; S)
imagetransform(build::Function, reconSize, S) = build(S, reconSize)
imagetransform(op, reconSize, S) = op

"""
    numimages(algo, acqData) -> Int

The number of images of size `reconSize` in the unknown of a subproblem of `algo`: 1 for the reconstructions that
solve for one image, the number of contrasts or basis functions for those that solve for all at once. A sparsifying
transform acts on each of them.
"""
numimages(::AbstractIterativeMRIRecoAlgorithm, ::AcquisitionData) = 1

export LeastSquaresSolverParameter
"""
    LeastSquaresSolverParameter(; solver = ADMMSpec(iterations = 30), regParams = RegularizationParameters())

The solver of an iterative reconstruction and its [`RegularizationParameters`](@ref). `solver` is a solver spec of
[TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl) with the options of the solver, such as
`CGNRSpec(iterations = 20)`, or a subtype of `TomographicProblems.AbstractLinearSolverSpec` of your own.

# Examples
```julia
LeastSquaresSolverParameter(solver = FISTASpec(iterations = 100),
  regParams = RegularizationParameters(penalties = [L1(1e-3)], sparseTrafo = "Wavelet"))

LeastSquaresSolverParameter(solver = ADMMSpec(rho = 0.1),
  regParams = RegularizationParameters(penalties = [L1(1e-3), L2(1e-4)], sparseTrafo = ["Wavelet", ""]))
```
"""
@parameter struct LeastSquaresSolverParameter{S <: AbstractLinearSolverSpec, R <: RegularizationParameters} <:
                  AbstractMRIRecoParameters
  "The method that computes the image, with its options."
  solver::S = ADMMSpec(; iterations = 30)
  regParams::R = RegularizationParameters()
end

"""
    (params::LeastSquaresSolverParameter)(algo, reconSize, n) -> (spec, penalties, constraints)

The solver spec, and the penalties and constraints of `regParams` for `n` images of size `reconSize`. Both are functions of
the TomographicProblems context, which builds them, with their transforms, for each subproblem and its storage: a transform
such as the wavelet transform keeps buffers and must not be shared by subproblems that run in parallel.
"""
function (params::LeastSquaresSolverParameter)(algo::Type{<:AbstractIterativeMRIRecoAlgorithm}, reconSize::NTuple, n::Int)
  (; solver, regParams) = params
  if solver isa KaczmarzSpec
    throw(ArgumentError("KaczmarzSpec needs single rows of the operator, which the encoding operators do not have. Solvers " *
                        "such as CGNRSpec and ADMMSpec need only products."))
  end
  return solver, ctx -> regParams(algo, reconSize, n, ctx), ctx -> regularizers(regParams.constraints, algo, reconSize, ctx)
end
