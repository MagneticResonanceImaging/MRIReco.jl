# Disposable standalone harness. Do not develop the UI into the root project.
import Pkg
mktempdir() do sandbox
    Pkg.activate(sandbox)
    ui = dirname(@__DIR__)
    Pkg.develop([Pkg.PackageSpec(path=dirname(ui)), Pkg.PackageSpec(path=ui)])
    script = joinpath(@__DIR__, "engine_launch.jl")
    run(`$(Base.julia_cmd()) --startup-file=no --project=$sandbox $script checkout`)
end
