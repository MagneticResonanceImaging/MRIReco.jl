# Run only in the discovery process. A CPU-only host needs no CUDA downloads.
import Libdl

function has_nvidia_device()
    (Sys.iswindows() || Sys.islinux()) || return false
    driver = Libdl.dlopen_e(Sys.iswindows() ? "nvcuda.dll" : "libcuda.so.1")
    driver == C_NULL && return false
    try
        init = Libdl.dlsym(driver, :cuInit)
        count = Libdl.dlsym(driver, :cuDeviceGetCount)
        n = Ref{Cint}(0)
        ccall(init, Cint, (Cuint,), 0) == 0 &&
            ccall(count, Cint, (Ref{Cint},), n) == 0 && n[] > 0
    finally
        Libdl.dlclose(driver)
    end
end

function prepare_cuda()
    use_cuda_environment()
    Base.find_package("CUDA") !== nothing && return
    has_nvidia_device() || return
    dir = cuda_environment()
    mkpath(dir)
    project = joinpath(dir, "Project.toml")
    isfile(project) || cp(joinpath(@__DIR__, "Project.toml"), project)
    @eval import Pkg
    Base.invokelatest() do
        Pkg.activate(dir; io=devnull)
        Pkg.instantiate(; io=devnull, allow_autoprecomp=false)
    end
end
