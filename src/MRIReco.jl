module MRIReco

using Reexport

@reexport using MRIBase
@reexport using MRIOperators
@reexport using RegularizedLeastSquares
@reexport using AbstractImageReconstruction
@reexport using AbstractImageReconstruction.StructUtils
@reexport using AbstractImageReconstruction.ScopedValues
using RelocatableFolders


using ProgressMeter
using AxisArrays
using LinearAlgebra
using Random
using OhMyThreads
using Unitful
using Adapt


include("UI.jl")
@static if VERSION >= v"1.12"
  include("CLI.jl")
end
include("Tools/Tools.jl")
include("Algorithms/Algorithms.jl")
include("Reconstruction/Reconstruction.jl")

function __init__()
  if Threads.nthreads() > 1
    BLAS.set_num_threads(1)
  elseif Sys.iswindows()
    BLAS.set_num_threads(1) # see https://github.com/JuliaLang/julia/issues/36976
  end
end

#include("precompile.jl")

end # module
