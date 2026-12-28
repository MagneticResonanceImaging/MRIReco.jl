# Run from the repository root with the environment described in README.md.
include("t1.jl")
include("ute.jl")

"""Reconstruct one acquisition with shared maps. The callback receives each result
before the next solve so large 3D intermediates can be released."""
function compare_coils(consume, acq; tv=0.01, sense_iters=6, cs_iters=4)
    consume(:rss, reconstruction(acq, :rss))
    maps = coilMapsFromDirect(acq)
    consume(:sense, reconstruction(acq, :sense; senseMaps=maps, iterations=sense_iters))
    consume(:cs, reconstruction(acq, :cs; senseMaps=maps, λ=tv,
                                iterations=cs_iters, iterationsCG=3, iterationsTV=5))
    nothing
end

function compare_t1_tv(consume, acq; weights=(0.035,0.08))
    length(encodingSize(acq)) == 3 || throw(ArgumentError("Expected volumetric encoding"))
    maps = coilMapsFromDirect(acq)
    for weight in weights
        GC.gc()
        img = reconstruction(acq, :cs; senseMaps=maps, λ=weight,
                             iterations=4, iterationsCG=3, iterationsTV=5)
        consume(weight,img)
        img = nothing
    end
    nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 3 || error("Usage: compare.jl t1 input.dat outdir [measurement] OR ute input.dat outdir nodes.npz [measurement]")
    kind, path, dest = ARGS[1:3]
    kind in ("ute","t1") || error("Use t1 or ute")
    index = kind=="ute" ? 5 : 4
    length(ARGS) in (index-1,index) || error("Invalid arguments")
    m = length(ARGS)==index ? parse(Int,ARGS[index]) : nothing
    acq = kind=="ute" ? ute_acquisition(path,ARGS[4];measurement=m) : t1_acquisition(path;measurement=m)
    mkpath(dest)
    compare_coils(acq) do method, image
        name = joinpath(dest,"$kind-$method.npy")
        isfile(name) && error("Output already exists")
        npzwrite(name,parent(image))
        println(method," ",size(image))
    end
end
