include("worker_bootstrap.jl")
for name in ("mrd_reader","siemens_reader","array_reader")
    MRIRecoUI.include(joinpath(UI_DIR,"src",name*".jl"))
end
try
    MRIRecoUI.ArrayReader.ingest(MRIRecoUI.JSON.parse(readline(stdin)))
    println("ready")
catch err
    println(err isa MRIRecoUI.SiemensReader.Rejected ? string(err.reason) : "invalid")
end
