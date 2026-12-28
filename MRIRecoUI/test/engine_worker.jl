include("../src/worker_bootstrap.jl")
if only(ARGS) == "overlay"
    use_cuda_environment()
    cuda_environment() in LOAD_PATH || error("The CUDA overlay was not resolved")
    Base.find_package("CUDA") === nothing && error("CUDA package missing from overlay")
end
import MRIReco
MRIReco === MRIRecoUI.MRIReco || error("Different MRIReco bindings")
println(MRIRecoUI.identify_engine(MRIReco).signature)
