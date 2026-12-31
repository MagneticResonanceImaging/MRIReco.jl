@parameter struct EmptyForTests <: AbstractMRIRecoParameters end
@reconstruction struct PlacerHolderAlgo <: AbstractIterativeMRIRecoAlgorithm
  parameter::EmptyForTests
end

include("Parameters/testParameters.jl")
include("testIterativeAlgorithms.jl")
include("testByName.jl")
include("testRegressions.jl")
include("testPlans.jl")
