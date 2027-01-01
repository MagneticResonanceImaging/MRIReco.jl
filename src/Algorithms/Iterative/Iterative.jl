function AbstractImageReconstruction.perform(algo::AbstractIterativeMRIRecoAlgorithm,
                                             acqData::AcquisitionData{T}) where T
  layout, reconSize = acquisitionlayout(acqData, algo.reconSize)
  xdomain, subproblems = iterativeProblem(algo, acqData, layout, reconSize)
  spec, penalties, constraints = algo.solverParams(algo, reconSize, numimages(algo, acqData))
  problem = TomographicProblem(xdomain, subproblems; storage = storagetype(algo.arrayType, T), penalties,
                               constraints)
  image = solve(problem, spec; executor = executor(algo, paralleldims(algo, layout)))
  return postprocess(algo, acqData, image)
end

postprocess(::AbstractIterativeMRIRecoAlgorithm, acqData::AcquisitionData, image::Tomograms.AbstractTomogram) = image

# the subproblems along `dims` run in parallel tasks; without such dimensions, all run one after another
executor(algo::AbstractIterativeMRIRecoAlgorithm, dims::Tuple) =
  isempty(dims) ? Serial() : Threaded(; dims, scheduler = get_scheduler(algo.scheduler, algo.arrayType))

# The layout of the data, which decides how the problem separates
abstract type AcquisitionLayout end

# two-dimensional encoding: each slice is a problem of its own; `red3d` if three-dimensional data was converted to
# slices and the image size was given as a volume
struct MultiSlice <: AcquisitionLayout
  red3d::Bool
end

# three-dimensional encoding: the volume is one problem
struct Volume <: AcquisitionLayout end

# the dimensions whose subproblems run in parallel; the operators are built per subproblem of them
paralleldims(::AbstractIterativeMRIRecoAlgorithm, ::MultiSlice) = (:repetition, :z)
paralleldims(::AbstractIterativeMRIRecoAlgorithm, ::Volume) = (:repetition,)

"""
    acquisitionlayout(acqData, reconSize) -> (layout, reconSize)

The layout of `acqData`, `MultiSlice` or `Volume`, and the image size of one problem: the size of a slice or of the
volume. `reconSize = nothing` takes the encoding size of the data.
"""
acquisitionlayout(acqData::AcquisitionData, ::Nothing) = acquisitionlayout(acqData, encodingSize(acqData))

function acquisitionlayout(acqData::AcquisitionData, reconSize::NTuple)
  encDims = ndims(trajectory(acqData, 1))
  if encDims == 3
    numSlices(acqData) > 1 && error("reconstruction of multiple 3d-encoded volumina is not yet supported")
    layout = Volume()
  else
    red3d = length(reconSize) == 3
    layout = MultiSlice(red3d)
    reconSize = red3d ? (reconSize[2], reconSize[3]) : reconSize
  end
  if encDims != length(reconSize)
    error("reco-dimensionality $(length(reconSize)) and encoding-dimensionality $(encDims) do not match")
  end
  return layout, reconSize
end

# the vector type the reconstruction computes with, complex in the precision T of the data
storagetype(arrayType, ::Type{T}) where T = typeof(arrayType{Complex{T}}(undef, 0))

# the size of the image of all slices
volumeSize(reconSize::NTuple{2, Int}, numSlice::Int) = (reconSize..., numSlice)
volumeSize(reconSize::NTuple{3, Int}, numSlice::Int) = reconSize

# a vector in the storage S, in its element type, for example the data of a subproblem on the device of its context
tostorage(S, x::AbstractVector) = convert(S, x)

"""
    iterativeDomain(acqData, reconSize; echoes = numContrasts(acqData), coils = 1)

The domain of the image of an iterative reconstruction: x, y, z, echo, coil and repetition, as [`makeImage`](@ref)
gives them. `echoes` is the length of the echo dimension (the number of basis functions of a subspace
reconstruction), `coils` that of the coil dimension (1 for the reconstructions that combine the coils).
"""
function iterativeDomain(acqData::AcquisitionData, reconSize::NTuple; echoes::Int = numContrasts(acqData),
                         coils::Int = 1, echotimes::Bool = true)
  sz = (volumeSize(reconSize, numSlices(acqData))..., echoes, coils, numRepetitions(acqData))
  return imageDomain(acqData, sz; echotimes)
end

# The scheduler and the options of the operators for an array type
scheduler(::Type{<:AbstractArray}) = DynamicScheduler()
copyOpsFn(::Type{<:AbstractArray}) = copy
# TODO also set nfftParams with new lower bound to MRIOperators 0.4.2
normalOpParams(::Type{aT}) where aT <: AbstractArray = (; :copyOpsFn => copyOpsFn(aT), MRIOperators.fftParams(aT)...)

get_scheduler(::Nothing, arrayType) = scheduler(arrayType)
get_scheduler(scheduler, arrayType) = scheduler

"""
    decorrelate(kdata, L_inv, numChan, blocks = [length(kdata)])

The k-space data `kdata` with its coils decorrelated by `L_inv` (no change for `nothing`). `kdata` consists of
blocks of the lengths `blocks`, one per contrast, each with the samples of all coils, coil after coil.
"""
function decorrelate(kdata::AbstractVector, L_inv, numChan::Int, blocks = [length(kdata)])
  isnothing(L_inv) && return kdata
  offsets = cumsum([0; blocks])
  return reduce(vcat, [vec(reshape(kdata[offsets[n]+1:offsets[n+1]], :, numChan) * L_inv') for n in eachindex(blocks)])
end

"""
    shutter!(image::Tomograms.AbstractTomogram, acqData)

Set the values outside the circle (or sphere) of the field of view to zero in the images of the contrasts with a
circular trajectory.
"""
function shutter!(image::Tomograms.AbstractTomogram, acqData::AcquisitionData)
  A = parent(image)                       # x, y, z, echo, coil, repetition
  twoD = ndims(trajectory(acqData)) == 2
  for j in Base.axes(A, 4)
    isCircular(trajectory(acqData, j)) || continue
    for r in Base.axes(A, 6), c in Base.axes(A, 5)
      if twoD
        foreach(z -> circularShutter!(view(A, :, :, z, j, c, r), 1.0), Base.axes(A, 3))
      else
        circularShutter!(view(A, :, :, :, j, c, r), 1.0)
      end
    end
  end
  return image
end

include("Standard.jl")
include("MultiEcho.jl")
include("MultiCoil.jl")
include("MultiCoilMultiEcho.jl")
include("MultiCoilMultiEchoSubspace.jl")
