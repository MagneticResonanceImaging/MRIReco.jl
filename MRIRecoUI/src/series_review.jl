# Records are scoped to an opaque acquisition ID and measurement number.
# They are a review history, never a substitute for fresh validation.
mutable struct SeriesReview
    records::Dict{Tuple{String,Int},NamedTuple}
    shared::Union{Nothing,NamedTuple}
    job::Union{Nothing,NamedTuple}
    token::String
end
SeriesReview() = SeriesReview(Dict{Tuple{String,Int},NamedTuple}(),nothing,nothing,secret()[1:12])

function series_snapshot(w)
    rows = NamedTuple[]
    for (i,row) in enumerate(w.rows)
        row.kind=="Siemens" || continue
        ids = sort([n for (id,n) in keys(w.series.records) if id==row.entry.id])
        if isempty(ids)
            push!(rows,(;position=i,row.number,measurement=nothing,echo=nothing,status="Inspect file"))
        end
        for n in ids
            r = w.series.records[(row.entry.id,n)]
            for echo in r.echoes
                push!(rows,(;position=i,row.number,measurement=n,echo,r.status,r.axis,r.value,r.unit,r.common))
            end
        end
    end
    job = w.series.job
    batch = if !isnothing(job) && hasproperty(job,:result)
        a=job.result
        (;job.state,job.label,job.frame,mapSpec=get(a,"mapSpec",nothing),method=a["method"],scale=a["scale"],device=a["device"],
          joint=get(a,"stats",nothing),baseline=isempty(get(a,"comparison",())) ? nothing : a["comparison"][job.frame],
          shifts=a["shifts"],original=isempty(a["prior"]) ? nothing : a["prior"][job.frame],
          times=a["times"],means=a["means"],sx=a["sx"],sy=a["sy"],pixels=a["previews"][job.frame])
    else
        job
    end
    (;rows,shared=!isnothing(w.series.shared),batch,token=w.series.token)
end

function inspected_rows!(w,entry,summary)
    any(r->r.entry.id==entry.id,w.rows) || return
    records = w.series.records
    for (n,meta) in enumerate(summary["measurements"])
        meta["profiles"]>0 || continue
        get!(records,(entry.id,n),(;echoes=[nothing],status="Inspect measurement",
            axis="",value=nothing,unit="",common=false))
    end
    d = summary["detail"]
    isnothing(d) && return
    key = (entry.id,d["number"])
    if !isnothing(w.series.shared) && w.series.shared.owner==key
        w.series.shared=nothing
    end
    haskey(records,key) || return
    state = d["grouped"] ? "Grouped · split first" : d["sampling"]=="cartesian" ? "Cartesian" : "Not validated"
    records[key] = (;echoes=d["echoIDs"],status=state,axis="",value=nothing,unit="",common=false)
end

function series_fields(fields)
    isempty(fields) && return (;axis="",value=nothing,unit="",share=false)
    length(fields)==4 || return
    axis,text,unit,share = fields
    share in ("0","1") && axis in ("none","TE","TI","TR","delay") || return
    axis=="none" && return (;axis="",value=nothing,unit="",share=share=="1")
    value = tryparse(Float64,text)
    unit in ("us","ms","s") && !isnothing(value) && isfinite(value) && 0<=value<=1e9 || return
    (;axis=String(axis),value,unit=String(unit),share=share=="1")
end

function bind_review!(w,m,entry,summary,bound)
    d = summary["detail"]
    t = d["trajectory"]
    isnothing(t["radialBlock"]) || return "geometry"
    fields = bound.series
    key = (entry.id,d["number"])
    index(id) = findfirst(r->r.entry.id==id,w.rows)
    pos = index(entry.id)
    p = get(t,"provenance",nothing)
    orientation = isnothing(p) ? ("xy","++") : (p["order"],p["polarity"])
    geometry = (d["conversion"]["grid"],d["conversion"]["fov"],d["samples"],
                d["profiles"],d["dwell"],d["ids"],orientation)
    if !isempty(fields.axis)
        isnothing(pos) && return "seriesInputs"
        for (other,row) in w.series.records
            (other==key || isempty(row.axis)) && continue
            (row.axis,row.unit)==(fields.axis,fields.unit) || return "seriesUnits"
            row.geometry==geometry || return "seriesGeometry"
            earlier = (index(other[1]),other[2]) < (pos,d["number"])
            (earlier ? row.value<fields.value : row.value>fields.value) || return "seriesOrder"
        end
    end
    common = fields.share || get(m.candidate,:shared,false)
    if fields.share
        w.series.shared = (;m.candidate.path,m.candidate.sig,m.candidate.preview,shared=true,binding=bound,owner=key)
    end
    metadata = (;fields.axis,fields.value,fields.unit,common,echo=only(d["echoIDs"]))
    if !isnothing(pos)
        w.series.records[key] = (;metadata...,echoes=d["echoIDs"],status="Validated",geometry,binding=bound)
    end
    t["series"] = metadata
    nothing
end
