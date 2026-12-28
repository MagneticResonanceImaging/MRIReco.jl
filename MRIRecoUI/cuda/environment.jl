# Shared by private Julia processes. Never activate a project in the user's REPL.
function cuda_environment()
    isfile(joinpath(@__DIR__, "Manifest.toml")) && return @__DIR__
    joinpath(first(DEPOT_PATH), "environments", "MRIRecoUI-CUDA-v$(VERSION.major).$(VERSION.minor)")
end

function use_cuda_environment()
    path = cuda_environment()
    if isfile(joinpath(path, "Manifest.toml"))
        push!(LOAD_PATH, path)
    end
end
