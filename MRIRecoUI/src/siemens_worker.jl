# Return only allowlisted aggregate data. Never print source paths or exceptions.
include("worker_bootstrap.jl")
MRIRecoUI.include(joinpath(UI_DIR,"src","mrd_reader.jl"))
MRIRecoUI.include(joinpath(UI_DIR,"src","siemens_reader.jl"))
const Reader = MRIRecoUI.SiemensReader

function inspect_local()
    n = read(stdin,Int64)
    0 < n <= 256*1024 || throw(Reader.Rejected(:limits))
    request = MRIRecoUI.JSON.parse(String(read(stdin,n)))
    path, expected = request["path"],request["signature"]
    check(st) = string(st)==expected || throw(Reader.Rejected(:changed))
    check(MRIRecoUI.checked_stamp(dirname(path),path))
    open(path,"r") do io
        check(MRIRecoUI.stamp(stat(io)))
        source = Reader.decoder(path)
        info = Reader.inspect(io,request["measurement"];source,selection=get(request,"selection",0))
        if !isnothing(info.detail) && info.detail.volume.candidate && info.detail.volume.sequence
            evidence=Reader.sequence_evidence(path,info.detail)
            info=(;info...,detail=(;info.detail...,sequenceEvidence=evidence))
        end
        nodes = nothing
        if haskey(request,"trajectory")
            d = info.detail
            result = Reader.bound_trajectory(io,path,d,request["trajectory"])
            nodes = result.nodes
            if hasproperty(result.detail,:xyz)
                info=(;info...,detail=result.detail)
            else
                d.volume.candidate && throw(Reader.Rejected(:geometry))
                review = Reader.profile_review(io,d,nodes;source)
                info = (; info...,detail=(;result.detail...,review))
            end
        end
        if haskey(request,"stage")
            saved = Reader.convertSiemensToMRD(io,info.detail,request["stage"],request["frequency"];nodes,source)
            info = (; info..., saved)
        end
        check(MRIRecoUI.stamp(stat(io)))
        (;info...,reader=String(source.reader))
    end
end

function serve_request()
    report = try
        (; summary=inspect_local(),error=nothing)
    catch err
        (; summary=nothing,error=err isa Reader.Rejected ? err.reason : :format)
    end
    println(MRIRecoUI.JSON.json(report))
    flush(stdout)
end
serve_request()
if ARGS==["session"]
    while !eof(stdin)
        serve_request()
    end
end
