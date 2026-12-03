module MRIBase

using AbstractNFFTs
using NFFTTools # for density compensation weights in trajectory
using LinearAlgebra: norm, cross, dot
using TomoImages: AbstractSpace, LPS


include("Trajectories/Trajectories.jl")
include("Datatypes/Datatypes.jl")
include("Datatypes/Flags.jl")
end # module
