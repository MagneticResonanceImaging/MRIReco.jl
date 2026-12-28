# No paths or XML cross the process boundary. Placement plans stay in Julia.
include("worker_bootstrap.jl")
MRIRecoUI.include(joinpath(UI_DIR, "src", "mrd_reader.jl"))
const Reader = MRIRecoUI.MRDReader
report = try
    n = read(stdin, Int64)
    info = n == 0 ? Reader.inspect_example(with_plans=true) : Reader.inspect(read(stdin,n); with_plans=true, unit=get(ARGS,1,""),family=Symbol(get(ARGS,2,"other")))
    (; info..., error=nothing)
catch err
    reason = err isa Reader.Rejected ? err.reason : :format
    (; summary=nothing, error=reason)
end
println(MRIRecoUI.JSON.json(report))
