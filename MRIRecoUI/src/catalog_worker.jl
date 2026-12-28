include("worker_bootstrap.jl")
for file in ("mrd_reader","siemens_reader","probe_catalog")
    MRIRecoUI.include(joinpath(UI_DIR,"src",file*".jl"))
end
requests=MRIRecoUI.JSON.parse(readline(stdin))
length(requests)<=MRIRecoUI.MRD_COUNT || error("Too many candidates")
results=map(requests) do req
    try
        MRIRecoUI.ProbeCatalog.inspect(req["path"],req["stamp"])
    catch
        nothing
    end
end
println(MRIRecoUI.JSON.json(results))
