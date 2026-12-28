# Only the OS picker can supply paths. WebSocket messages contain indices.
include("series_review.jl")
include("echo_batch.jl")
mutable struct Workspace
    revision::Int
    state::Symbol
    rows::Vector{NamedTuple}
    report::NamedTuple
    target::String
    process::Union{Nothing,Base.Process}
    task::Union{Nothing,Task}
    stage::Union{Nothing,String}
    adapter::Union{Nothing,NamedTuple}
    formats::String
    keep_mrd::Bool
    saves::Vector{NamedTuple}
    writers::Vector{Task}
    series::SeriesReview
    spatial_source::Symbol
    dicom::Union{Nothing,NamedTuple}
    downloads::Vector{NamedTuple}
    project::ProjectSession
    companions::Vector{NamedTuple}
    ktraj::Union{Nothing,NamedTuple}
    picking::Bool
    reader::String
end
Workspace() = Workspace(0,:idle,NamedTuple[],(;),"",nothing,nothing,nothing,nothing,"110",false,NamedTuple[],Task[],SeriesReview(),:none,nothing,NamedTuple[],ProjectSession(),NamedTuple[],nothing,false,"twix")

function workspace_snapshot(w,s=nothing)
    rows = [(;r.kind,r.number,r.bytes,r.info,datasets=get(r,:datasets,nothing),teHint=r.kind=="Siemens" ? echo_hint(r.entry.path) : nothing) for r in w.rows]
    downloads=[(;d.label,d.kind,d.method) for d in w.downloads]
    detected=isnothing(s) ? nothing : detected_geometry(s)
    ktraj=isnothing(w.ktraj) ? nothing : w.ktraj.preview
    companions=[c.preview for c in w.companions]
    (;companions,ktraj,detected,w.reader,w.revision,w.state,rows,w.report,w.target,w.formats,w.keep_mrd,w.saves,downloads,dicom=w.dicom,series=series_snapshot(w))
end

function picker_command(folder; trajectory=false)
    if Sys.iswindows()
        exe = something(Sys.which("pwsh"),Sys.which("powershell.exe"))
        script = joinpath(@__DIR__,"picker.ps1")
        return Cmd(`$exe -NoProfile -STA -File $script $(trajectory ? "trajectory" : folder ? "folder" : "file")`;windows_hide=true)
    elseif Sys.isapple()
        code = folder ? "POSIX path of (choose folder)" : "POSIX path of (choose file)"
        return `osascript -e $code`
    end
    folder ? `zenity --file-selection --directory` : `zenity --file-selection`
end

function workspace_row(root,path,i,ext=lowercase(splitext(path)[2]))
    kind = ext==".dat" ? "Siemens" : ext in MRD_EXTENSIONS ? "MRD" :
           ext==".c64" ? "Array" : ext==".cfl" ? "CFL" : ext==".df" ? "DF" : ""
    isempty(kind) && return
    sig = checked_stamp(root,path)
    isnothing(sig) && return
    entry = MRDEntry(secret()[1:24],path,sig)
    info = if kind=="CFL"
        hdr = splitext(path)[1]*".hdr"
        st = checked_stamp(root,hdr)
        if !isnothing(st) && 0<st.size<=4096
            dims = filter(x->!startswith(x,"#") && !isempty(x),strip.(readlines(hdr)))
            !isempty(dims) && occursin(r"^[0-9 \t]+$",first(dims)) ? first(dims) : "Invalid HDR"
        else
            "Missing HDR"
        end
    elseif kind=="DF" && sig.size>=16
        h = open(io->read!(io,zeros(Int32,4)),path)
        join(h[2:4]," × ")
    else
        ext
    end
    (;kind,number=i,bytes=sig.size,entry,info)
end

include("bruker.jl")
include("selection.jl")

function reset_input!(m,root,entries)
    stop_mrd!(m)
    m.root = root
    m.entries = entries
    m.scoped = true
end

function remove_stage!(w)
    isnothing(w.stage) && return
    # Only a private directory created by mktempdir for the adapter.
    rm(w.stage;recursive=true,force=true)
    w.stage = nothing
    w.adapter = nothing
end

function prepare_array!(s,row,opts)
    dataset=trajectory=nothing
    if row.kind=="K-space"
        isempty(opts) && return
        length(opts)==(opts[1]=="xyz" ? 18 : 17) || return
        dataset=tryparse(Int,opts[13])
        any(d->d["index"]==dataset,row.datasets) || return
        if opts[1]!="cartesian"
            isnothing(s.workspace.ktraj) && return
            tr=s.workspace.ktraj
            signal=only(filter(d->d["index"]==dataset,row.datasets))
            if !AxisInference.compatible_groups(signal,tr.preview.datasets,opts[17])
                s.workspace.state=:invalid
                s.workspace.revision+=1
                return
            end
            trajectory=(;tr.path,stamp=string(tr.sig),options=String.(opts[14:17]))
        end
    else
        row.kind in ("Array","CFL","DF","Bruker") && length(opts)==12 || return
    end
    stage = realpath(mktempdir())
    request = (;row.entry.path,row.kind,headers=get(row,:headers,nothing),dataset,trajectory,depth=length(opts)==18 ? opts[18] : "",stamp=string(row.entry.stamp),options=String.(opts[1:12]),
               out=joinpath(stage,"prepared.mrd"))
    worker = joinpath(@__DIR__,"array_worker.jl")
    cmd = worker_command(worker)
    function accept(lines)
        last(lines)=="ready" || error("Array preparation failed")
        sig = checked_stamp(stage,request.out)
        !isnothing(sig) && sig.size<=MRD_LIMIT || error("Invalid MRD")
        (;stage,entry=MRDEntry(secret()[1:24],request.out,sig),adapter=(;row.kind,row.number,options=String.(opts[1:min(end,16)]),selection=length(opts)>=17 ? String(opts[17]) : ""))
    end
    workspace_job!(s,cmd,accept;request)
end

function install_array!(s,value)
    w=s.workspace
    reset_input!(s.mrd,value.stage,[value.entry])
    remove_stage!(w)
    w.stage,w.adapter,w.target,w.state = value.stage,value.adapter,"mrd",:ready
    mrd_command!(s,"mrd:$(s.mrd.revision):$(value.entry.id)")
end

function install_selection!(s,selection)
    w = s.workspace
    (;root,rows,report) = selection
    isempty(rows) && !report.bruker && return (w.state=:empty)
    w.reader=get(selection,:reader,"twix")
    reset_input!(s.mrd,root,MRDEntry[r.entry for r in rows if r.kind=="MRD"])
    reset_input!(s.dat,root,MRDEntry[r.entry for r in rows if r.kind=="Siemens"])
    remove_stage!(w)
    w.series = SeriesReview()
    w.keep_mrd=false
    w.spatial_source=:none
    w.dicom = nothing
    w.companions=get(selection,:companions,NamedTuple[])
    w.ktraj=nothing
    w.rows,w.report,w.state = rows,report,:ready
    if length(rows)==1 && !report.folder
        open_row!(s,only(rows))
    end
end

function open_row!(s,row)
    w = s.workspace
    if row.kind=="Siemens"
        w.target = "dat"
        dat_command!(s,"dat:$(s.dat.revision):$(row.entry.id)")
    elseif row.kind=="MRD"
        w.target = "mrd"
        if s.mrd.root!=dirname(row.entry.path) || !any(e->e.id==row.entry.id,s.mrd.entries)
            reset_input!(s.mrd,dirname(row.entry.path),MRDEntry[r.entry for r in w.rows if r.kind=="MRD"])
            remove_stage!(w)
        end
        mrd_command!(s,"mrd:$(s.mrd.revision):$(row.entry.id)")
    else
        w.ktraj=nothing
        w.target = "array-$(row.number)"
    end
end

function workspace_job!(s,cmd,consume;request=nothing,install=install_selection!)
    w = s.workspace
    rev = w.revision
    w.state = :busy
    w.picking=isnothing(request)
    w.task = @async begin
        outcome = :unavailable
        try
            io = open(pipeline(cmd;stderr=devnull),isnothing(request) ? "r" : "r+")
            try
                lock(s.lock) do
                    if s.stopping || rev!=w.revision
                        kill(io)
                    else
                        w.process = io
                    end
                end
                if !isnothing(request)
                    println(io,JSON.json(request))
                    flush(io)
                end
                lines = readlines(io)
                lock(s.lock) do
                    w.revision==rev && (w.picking=false)
                end
                outcome = isnothing(request) ? (success(io) || Sys.islinux() ? :cancelled : :unavailable) : :invalid
                if !isnothing(request) && length(lines)==1 && only(lines) in
                        ("axes","keys","nodecount","geometry","timing","scale","coordinates","ordering","coverage")
                    outcome=Symbol("array_",only(lines))
                elseif success(io) && !isempty(lines)
                    value = consume(lines)
                    lock(s.lock) do
                        if !s.stopping && rev==w.revision
                            isnothing(request) ? install(s,value) : install_array!(s,value)
                        end
                    end
                end
            finally
                close(io)
            end
        catch err
            outcome = err isa ArgumentError ? :count : err isa ProbeFailure ? :unsupported : isnothing(request) ? :unavailable : :invalid
        finally
            if !isnothing(request) && w.stage!=dirname(request.out)
                rm(dirname(request.out);recursive=true,force=true)
            end
            lock(s.lock) do
                if rev==w.revision
                    w.picking=false
                    w.process = nothing
                    w.state==:busy && (w.state=outcome)
                    w.revision+=1
                end
            end
        end
    end
end

function workspace_command!(s,message)
    w = s.workspace
    p = split(message,':')
    length(p)>=3 && p[2]==string(w.revision) || return
    op = p[3]
    if w.state==:busy
        if op=="cancel"
            w.revision+=1
            w.state=:cancelled
            w.picking=false
            w.series.job!==nothing && w.series.job.state=="running" && (w.series.job=nothing)
            !isnothing(w.process) && process_running(w.process) && kill(w.process)
            w.process=nothing
        end
        return
    end
    if op=="dicom"
        w.revision+=1
        w.target=""
        w.dicom=nothing
        w.state=:ready
        if p[4:end]!=["off"]
            try
                detected=detected_geometry(s)
                isnothing(detected) && error("Inspect input first")
                g=DerivedDICOM.geometry(p[4:end])
                detected.values.volume && iszero(g.step) && error("Missing slice step")
                w.dicom=g
            catch
                w.state=:geometry
            end
        end
        return
    end
    if op=="keepmrd" && length(p)==4 && p[4] in ("0","1")
        w.keep_mrd=p[4]=="1"
        w.revision+=1
        return
    end
    if op=="formats" && length(p)==4 && occursin(r"^[01]{3}$",p[4])
        w.formats = p[4]
        w.revision+=1
        w.target=""
        return
    end
    s.demo.state==:idle && s.mrd.state!=:loading && s.dat.state!=:loading || return
    w.revision+=1
    w.target=""
    if op=="echoes" && length(p) in (11,12,13) && p[end]=="confirmed"
        start_echoes!(s,p[4:end-1])
    elseif op=="frame" && length(p)==4
        job=w.series.job
        i=tryparse(Int,p[4])
        if !isnothing(job) && job.state=="ready" && !isnothing(i) && i in eachindex(job.result["times"])
            w.series.job=(;job...,frame=i)
        end
    elseif op in ("trajectory","validate","reuse","edit")
        m = s.dat
        length(p)>=4 && p[4]==string(m.revision) && m.state==:ready && isempty(m.plans) || return
        d = m.summary["detail"]
        select_geometry!(s,:dat,false)
        if op=="edit" && !isnothing(m.candidate) && external_binding(m.trajectory_stamp)
            m.summary = m.candidate.original
            m.trajectory_stamp = m.error = nothing
            m.revision += 1
            inspected_rows!(w,only(filter(e->e.id==m.selected,m.entries)),m.summary)
            return
        end
        !isnothing(d) && d["conversion"]["block"]=="trajectory" || return
        if op=="reuse" && !isnothing(w.series.shared)
            shared = w.series.shared
            if checked_stamp(dirname(shared.path),shared.path)!=shared.sig
                w.series.shared=nothing
                m.error="changed"
                m.revision+=1
                return
            end
            install_trajectory!(s,(;shared...,preview=(;shared.preview...,id=secret()[1:16],shared=true)))
        elseif op=="trajectory"
            try
                workspace_job!(s,picker_command(false;trajectory=true),trajectory_candidate;install=install_trajectory!)
            catch
                w.state=:unavailable
            end
        elseif op=="validate" && length(p) in (15,16,19) && !isnothing(m.candidate) && p[end]=="confirmed"
            index = findfirst(e->e.id==m.selected,m.entries)
            isnothing(index) && return
            xyz=length(p)==16
            xyz==d["volume"]["candidate"] && (!xyz || d["volume"]["external"]) || return
            series = series_fields(xyz ? String[] : p[15:end-1])
            if isnothing(series)
                m.error="seriesInputs"
                m.revision+=1
                return
            end
            expected = (;m.candidate.path,m.candidate.sig,options=String.([p[5:(xyz ? 15 : 14)];p[end]]),series)
            entry = m.entries[index]
            measurement = d["number"]
            m.revision+=1
            rev = m.revision
            m.state,m.error = :loading,nothing
            m.task = @async inspect_mrd(s,rev,entry;measurement,attach=true,expected,selection=d["volume"]["selection"])
        end
    elseif op=="companion" && length(p)==5
        idx=tryparse(Int,p[5])
        !isnothing(idx) && idx in eachindex(w.companions) || return
        tr=w.companions[idx]
        checked_stamp(dirname(tr.path),tr.path)==tr.sig || return (w.state=:invalid)
        if p[4]=="array" && any(r->r.kind=="K-space",w.rows)
            w.ktraj=tr
            w.state=:ready
        elseif p[4]==string(s.dat.revision) && s.dat.state==:ready && isempty(s.dat.plans)
            install_trajectory!(s,tr)
        end
    elseif op=="ktraj" && any(r->r.kind=="K-space",w.rows)
        w.ktraj=nothing
        function install_nodes(session,tr)
            session.workspace.ktraj=tr
            session.workspace.state=:ready
        end
        workspace_job!(s,picker_command(false;trajectory=true),trajectory_candidate;install=install_nodes)
    elseif op in ("file","folder")
        try
            folder = op=="folder"
            reader=length(p)==3 ? "twix" : String(p[4])
            length(p)<=4 && reader in ("native","twix") || return
            workspace_job!(s,picker_command(folder),lines->(;selected_inputs(lines,folder)...,reader))
        catch
            w.state=:unavailable
        end
    elseif length(p)>=4
        i = tryparse(Int,p[4])
        !isnothing(i) && i in eachindex(w.rows) || return
        if op=="open"
            open_row!(s,w.rows[i])
        elseif op in ("up","down")
            j = op=="up" ? i-1 : i+1
            if j in eachindex(w.rows)
                w.rows[i],w.rows[j] = w.rows[j],w.rows[i]
                w.series = SeriesReview()
                w.keep_mrd=false
                w.spatial_source=:none
                stop_mrd!(s.dat)
            end
        elseif op=="prepare"
            prepare_array!(s,w.rows[i],p[5:end])
        end
    end
end

function install_trajectory!(s,value)
    s.dat.candidate = (;value...,original=s.dat.summary)
    s.dat.error = nothing
    s.dat.revision += 1
    s.workspace.state = :ready
end

function select_geometry!(s,source,keep)
    w=s.workspace
    if !keep || w.spatial_source!=source
        w.dicom=nothing
    end
    w.spatial_source=source
end

function detected_geometry(s)
    dat=s.workspace.spatial_source==:dat
    m=dat ? s.dat : s.mrd
    m.state==:ready && m.selected!="example" || return nothing
    v=m.summary
    if dat
        d=v["detail"]
        isnothing(d) && return nothing
        plan=d["conversion"]
        isnothing(plan["block"]) || return nothing
        grid,fov=plan["grid"],plan["fov"]
        pose=get(d,"pose",nothing)
        sequence=nothing
        group=d["number"]
    else
        options=v["preparation"]["options"]
        group=m.prepared>0 ? m.prepared : length(options)==1 ? 1 : 0
        grid,fov=v["grid"],v["fov"]
        preview=group==0 ? nothing : options[group]["preview"]
        pose=isnothing(preview) ? nothing : get(preview,"pose",nothing)
        sequence=get(v,"sequence",nothing)
    end
    values=DerivedDICOM.suggest(grid,fov,pose)
    (;source=dat ? "Siemens" : "MRD",id=m.selected,group,sequence,values)
end
