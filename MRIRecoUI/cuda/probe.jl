# This process performs device discovery only. No scan or reconstruction is passed.
include("environment.jl")
if get(ENV,"MRIRECOUI_INTEGRATED","0") == "1"
    "@stdlib" in LOAD_PATH || push!(LOAD_PATH, "@stdlib")
    include("setup.jl")
    try
        prepare_cuda()
    catch
        println("failed")
        exit(0)
    end
else
    use_cuda_environment()
end
if Base.find_package("CUDA") === nothing
    println("missing")
else
    try
        @eval import CUDA
        if CUDA.functional()
            for device in CUDA.devices()
                println("device ", CUDA.name(device))
            end
        else
            println("unavailable")
        end
    catch
        println("failed")
    end
end
