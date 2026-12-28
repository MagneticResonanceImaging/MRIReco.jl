using MRIReco, MRISampling, MRISimulation, MRIReco.FFTW
using MRIReco.RegularizedLeastSquares
using Test
using LinearAlgebra
using Random
using ImageUtils
using Scratch

const tmpdir  = @get_scratch!("tmp")
@info "If you want to check the output of the tests, please head to $tmpdir."

areTypesDefined = @isdefined arrayTypes
arrayTypes = areTypesDefined ? arrayTypes : [Array] # , JLArray]
@testset "MRIReco" begin
  include("testTools.jl")
  include("testIO.jl")
  include("testReconstruction.jl")
  include("testCoilReconstruction.jl")
  include("testCoilCorrection.jl")
  include("testSpecificApplications.jl")
  include("Algorithms/testAlgorithms.jl")
end