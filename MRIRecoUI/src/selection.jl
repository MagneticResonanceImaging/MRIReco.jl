# Selection runs after the native picker, outside the session lock. Paths remain local.
struct ProbeFailure <: Exception end

function catalog_batch(files)
    isempty(files) && return Any[]
    length(files)<=MRD_COUNT || throw(ArgumentError("Too many inputs"))
    worker=worker_command(joinpath(@__DIR__,"catalog_worker.jl"))
    open(pipeline(worker;stderr=devnull),"r+") do io
        println(io,JSON.json([(;f.path,stamp=string(f.sig)) for f in files]))
        flush(io)
        line=readline(io)
        success(io) && !isempty(line) || throw(ProbeFailure())
        results=JSON.parse(line)
        length(results)==length(files) || throw(ProbeFailure())
        results
    end
end

function candidate(file,c;signal=false)
    isnothing(c) && throw(ProbeFailure())
    datasets=c[signal ? "signal" : "nodes"]
    legacy=c["legacy"]
    isempty(datasets) && (signal || !legacy) && throw(ProbeFailure())
    (;file.path,file.sig,preview=(;id=secret()[1:16],format=c["format"],bytes=file.sig.size,legacy,datasets))
end

function trajectory_candidate(lines;signal=false)
    path=only(lines)
    isfile(path) && !islink(path) || throw(ProbeFailure())
    path=realpath(path)
    sig=checked_stamp(dirname(path),path)
    !isnothing(sig) && 0<sig.size<=MRD_LIMIT || throw(ProbeFailure())
    file=(;path,sig)
    candidate(file,only(catalog_batch([file]));signal)
end

function selected_inputs(paths,folder)
    root=realpath(folder ? only(paths) : dirname(first(paths)))
    names=folder ? readdir(root) : basename.(paths)
    folder || all(p->realpath(dirname(p))==root,paths) || error("Mixed roots")
    length(names)<=4096 || throw(ArgumentError("Too many directory entries"))
    files=NamedTuple[]
    numeric=NamedTuple[]
    for name in names
        (startswith(name,".") || name=="practice.coil.h5") && continue
        path=joinpath(root,name)
        sig=checked_stamp(root,path)
        (isnothing(sig) || sig.size==0) && continue
        fmt=InputProbe.detect(path)
        ext=lowercase(splitext(name)[2])
        if isempty(fmt)
            # Headerless raw formats require their original suffix.
            ext in (".c64",".df",".cfl") || continue
            fmt=ext
        end
        if fmt in InputProbe.NUMERIC
            push!(numeric,(;path,sig))
        end
        push!(files,(;path,sig,fmt,index=length(numeric)))
        length(files)<=MRD_COUNT || throw(ArgumentError("Too many inputs"))
    end
    # Limit automatic discovery to conventional names next to a single Siemens file.
    nearby=NamedTuple[]
    if !folder && length(files)==1 && only(files).fmt==".dat"
        for name in ("ktraj_data","ktraj","trajectory","nodes"), ext in (".npz",".npy",".jld2",".mat",".csv")
            path=joinpath(root,name*ext)
            sig=checked_stamp(root,path)
            if !isnothing(sig) && 0<sig.size<=MRD_LIMIT
                push!(nearby,(;path,sig))
            end
        end
    end
    catalogs=catalog_batch(numeric)
    rows=NamedTuple[]
    companions=NamedTuple[]
    rejected=0
    matched=0
    for f in files
        checked_stamp(root,f.path)==f.sig || throw(ProbeFailure())
        fmt=f.fmt
        if fmt in InputProbe.NUMERIC
            c=catalogs[f.index]
            if isnothing(c)
                rejected+=1
                continue
            end
            fmt=c["format"]
            if fmt!=".mrd"
                if c["legacy"] || !isempty(c["nodes"])
                    push!(companions,candidate(f,c))
                end
                matched+=1
                isempty(c["signal"]) && continue
                entry=MRDEntry(secret()[1:24],f.path,f.sig)
                push!(rows,(;kind="K-space",number=length(rows)+1,bytes=f.sig.size,
                            entry,info=fmt,datasets=c["signal"]))
                continue
            end
        end
        row=workspace_row(root,f.path,length(rows)+1,fmt)
        isnothing(row) && continue
        matched+=1
        push!(rows,row)
    end
    if 0<length(nearby)<=4 && sum(f.sig.size for f in nearby)<=256*1024^2
        try
            for (file,cat) in zip(nearby,catalog_batch(nearby))
                isnothing(cat) && continue
                isempty(cat["nodes"]) && !cat["legacy"] && continue
                checked_stamp(root,file.path)==file.sig && push!(companions,candidate(file,cat))
            end
        catch err
            err isa InterruptException && rethrow()
            # Optional coordinates must never block opening the signal.
        end
    end
    !folder && isempty(rows) && throw(ProbeFailure())
    has(name)=!isnothing(checked_stamp(root,joinpath(root,name)))
    bruker=folder && (has("acqp") || has("method") || has("fid") || has("rawdata.job0") || isdir(joinpath(root,"pdata")))
    raw=!bruker ? "none" : has("fid") ? "fid" : has("rawdata.job0") ? "rawdata.job0" : "missing"
    if bruker && raw=="fid"
        try
            g=bruker_grid(root)
            push!(rows,(;kind="Bruker",number=length(rows)+1,bytes=g.sig.size,
                entry=MRDEntry(secret()[1:24],g.path,g.sig),headers=string((g.acqp,g.method)),
                info=join((g.nx,g.ny,1,g.nc)," × ")))
            matched+=1
        catch err
            err isa InterruptException && rethrow()
            # Unsupported folders still have an inspection report.
        end
    end
    trajectories=max(length(companions),count(n->occursin(r"(?i)\.(trajectory\.csv|nodes\.f32|traj)$",n),names))
    maps=count(n->endswith(lowercase(n),".coil.h5") || endswith(lowercase(n),".field.csv"),names)
    report=(;folder,trajectories,maps,rejected,ignored=length(names)-matched-rejected,
            bruker,raw,params=bruker && has("acqp") && has("method"),images=bruker && isdir(joinpath(root,"pdata")))
    (;root,rows,report,companions)
end
