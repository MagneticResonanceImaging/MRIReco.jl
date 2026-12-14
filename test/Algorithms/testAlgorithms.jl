@parameter struct EmptyForTests <: AbstractMRIRecoParameters end
@reconstruction struct PlacerHolderAlgo <: AbstractIterativeMRIRecoAlgorithm
  @parameter parameter::EmptyForTests
end

include("Parameters/testParameters.jl")
include("testIterativeParameters.jl")
include("testDictInterface.jl")
include("testRegressions.jl")
#include("testPlanReconstructions.jl")