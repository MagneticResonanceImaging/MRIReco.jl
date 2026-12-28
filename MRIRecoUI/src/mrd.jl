# Only Julia can approve a directory. The browser can request an opaque ID.
const MRD_LIMIT = 128 * 1024^2
const MRD_EXTENSIONS = (".mrd",".h5",".hdf5")
const MRD_COUNT = 100

struct MRDEntry
    id::String
    path::String
    stamp::NamedTuple
end
mutable struct MRDSession
    scoped::Bool
    root::Union{Nothing,String}
    entries::Vector{MRDEntry}
    revision::Int
    state::Symbol
    selected::String
    summary::Any
    plans::Vector{Any}
    prepared::Int
    error::Union{Nothing,String}
    task::Union{Nothing,Task}
    process::Union{Nothing,Base.Process}
    trajectory_stamp::Union{Nothing,NamedTuple}
    candidate::Union{Nothing,NamedTuple}
end

function MRDSession(root)
    if !isnothing(root)
        root isa AbstractString && !isempty(root) && isdir(root) ||
            throw(ArgumentError("Choose an existing MRD input directory"))
        root = realpath(root)
    end
    MRDSession(false,root, MRDEntry[], 0, :idle, "", nothing, Any[], 0, nothing, nothing, nothing, nothing, nothing)
end

stamp(st) = (; st.device, st.inode, st.size, st.mtime, st.ctime, st.nlink)
function checked_stamp(root,path)
    dirname(path) == root && !islink(path) && isfile(path) &&
        realpath(path) == path || return nothing
    st = stat(path)
    st.nlink == 1 ? stamp(st) : nothing
end

function file_catalog(root, extensions=MRD_EXTENSIONS)
    entries = MRDEntry[]
    isnothing(root) && return entries
    for name in readdir(root)
        (startswith(name,".") || name=="practice.coil.h5") && continue
        lowercase(splitext(name)[2]) in extensions || continue
        path = joinpath(root,name)
        signature = checked_stamp(root,path)
        isnothing(signature) && continue
        length(entries) < MRD_COUNT || throw(ArgumentError("Too many inputs"))
        push!(entries,MRDEntry(secret()[1:24],path,signature))
    end
    entries
end

function read_source(root,entry)
    checked_stamp(root,entry.path) == entry.stamp || error("Changed source")
    0 < entry.stamp.size <= MRD_LIMIT || error("Invalid source size")
    open(entry.path,"r") do file
        stamp(stat(file)) == entry.stamp || error("Replaced source")
        bytes = read(file,entry.stamp.size)
        length(bytes) == entry.stamp.size && stamp(stat(file)) == entry.stamp &&
            checked_stamp(root,entry.path) == entry.stamp || error("Changed source")
        bytes
    end
end

function mrd_snapshot(m;siemens=false)
    safe_extension(path) = siemens ? ".dat" : lowercase(splitext(path)[2]) in MRD_EXTENSIONS ? lowercase(splitext(path)[2]) : ".mrd"
    files = [(; e.id, bytes=e.stamp.size, extension=safe_extension(e.path))
             for e in m.entries]
    candidate = isnothing(m.candidate) ? nothing : m.candidate.preview
    (; candidate, enabled=!isnothing(m.root), m.scoped, files, m.revision, m.state, m.selected, m.prepared, m.summary, m.error)
end

function stop_mrd!(m;keep_worker=false)
    m.revision += 1
    m.selected = ""
    m.plans = Any[]
    m.prepared = 0
    m.candidate = m.trajectory_stamp = nothing
    m.summary = m.error = nothing
    m.state = :idle
    if !keep_worker && !isnothing(m.process)
        process_running(m.process) && kill(m.process)
        m.process = nothing
    end
end

# Link a complete file atomically. Unlike rename, this never replaces a target.
function publish_mrd(stage, dest)
    hardlink(stage,dest)
    rm(stage)
end

# A selected trajectory may live outside the signal directory. Only the local
# picker supplies its path. Browser messages and result metadata never carry it.
external_binding(b) = !isnothing(b) && hasproperty(b,:path)
trajectory_payload(b) = external_binding(b) ? (;b.path,stamp=string(b.sig),b.options) : string(b)
function unchanged_trajectory(path,b)
    external_binding(b) ? checked_stamp(dirname(b.path),b.path)==b.sig :
        checked_stamp(dirname(path),path)==b
end

function inspect_mrd(s, rev, entry; measurement=nothing, save=false, frequency=nothing, attach=false, expected=nothing, selection=0, volume_args=String[])
    dat = !isnothing(measurement)
    m = dat ? s.dat : s.mrd
    summary = nothing
    plans = Any[]
    reason = "worker"
    proc = staging = companion = bound = nothing
    reusable=dat && m.scoped && !save
    parked=false
    try
        bytes = if dat
            reason = "changed"
            checked_stamp(m.root,entry.path) == entry.stamp || return
            # A private pipe keeps local paths out of process arguments and logs.
            request = (; entry.path,signature=string(entry.stamp),measurement,selection)
            if attach
                reason = "sidecar"
                companion = entry.path * ".$measurement.trajectory.csv"
                bound = external_binding(expected) ? expected : checked_stamp(m.root,companion)
                !isnothing(bound) && (external_binding(bound) || 0<bound.size<=128*1024^2) || return
                reason = "changed"
                unchanged_trajectory(companion,bound) && (!save || bound==expected) || return
                request = (; request...,trajectory=trajectory_payload(bound))
            end
            if save
                reason = "storage"
                staging = mktempdir(m.root; prefix=".mri-")
                request = (; request...,stage=joinpath(staging,"verified.mrd"),frequency)
            end
            codeunits(JSON.json(request))
        elseif isnothing(entry)
            UInt8[]
        else
            reason = "changed"
            read_source(m.root,entry)
        end
        reason = "worker"
        worker = joinpath(@__DIR__, dat ? "siemens_worker.jl" : "mrd_worker.jl")
        cmd = addenv(worker_command(worker,reusable ? ["session"] : volume_args),"MRIUI_SIEMENS_READER"=>s.workspace.reader)
        proc = lock(s.lock) do
            (s.stopping || rev != m.revision) && return nothing
            if reusable && !isnothing(m.process) && process_running(m.process)
                return m.process
            end
            !isnothing(m.process) && process_running(m.process) && kill(m.process)
            m.process = open(pipeline(cmd; stderr=devnull),"r+")
        end
        isnothing(proc) && return
        write(proc,Int64(length(bytes)))
        write(proc,bytes)
        flush(proc)
        line = readline(proc)
        (reusable || success(proc)) || return
        reply = JSON.parse(line)
        if !isnothing(entry)
            reason = "changed"
            checked_stamp(m.root,entry.path) == entry.stamp || return
        end
        reason = reply["error"]
        plans = Any[get(reply,"plans",Any[])...]
        summary = reply["summary"]
    catch
        # Do not propagate native parser errors, user metadata or local paths.
    finally
        if reusable && !isnothing(summary) && !attach
            parked=lock(s.lock) do
                !s.stopping && m.revision==rev && m.process===proc && !isnothing(proc)
            end
        end
        if !parked && !isnothing(proc)
            process_running(proc) && kill(proc)
            close(proc)
        end
        try
          lock(s.lock) do
            if !s.stopping && m.revision == rev
                if dat && !attach && !save && !isnothing(summary)
                    inspected_rows!(s.workspace,entry,summary)
                end
                if attach && !isnothing(summary)
                    if unchanged_trajectory(companion,bound)
                        if haskey(summary["detail"],"xyz")
                            external_binding(bound) || error("Expected external coordinates")
                        elseif save && external_binding(bound)
                            summary["detail"]["trajectory"]["series"] = bound.review
                        elseif external_binding(bound)
                            reason = bind_review!(s.workspace,m,entry,summary,bound)
                            isnothing(reason) || (summary=nothing)
                        end
                        isnothing(summary) || (m.trajectory_stamp = bound)
                    else
                        summary,reason = nothing,"changed"
                    end
                end
                if save && !isnothing(summary)
                    try
                        name = "verified-" * secret()[1:16] * ".mrd"
                        dest = joinpath(m.root,name)
                        checked_stamp(m.root,entry.path)==entry.stamp || error("changed")
                        publish_mrd(joinpath(staging,"verified.mrd"),dest)
                        sig = checked_stamp(m.root,dest)
                        summary["saved"]["name"] = name
                        summary["saved"]["reopen"] = sig.size <= MRD_LIMIT
                        plans = Any[MRDEntry(secret()[1:24],dest,sig)]
                    catch
                        summary,reason = nothing,"storage"
                    end
                end
                if parked
                    Timer(120) do _
                        lock(s.lock) do
                            if m.process===proc && m.state!=:loading
                                m.process=nothing
                                process_running(proc) && kill(proc)
                            end
                        end
                    end
                else
                    m.process=nothing
                end
                if attach && !save && isnothing(summary) && !isnothing(m.candidate)
                    summary = m.summary
                end
                m.summary = summary
                m.plans = plans
                m.error = reason
                m.state = isnothing(summary) ? :failed : :ready
            end
          end
        finally
            isnothing(staging) || rm(staging;recursive=true,force=true)
        end
    end
end

# Require a fresh inspection and explicit confirmation of physical axes/order.
function run_radial!(s,m)
    m.state==:ready && s.demo.state==:idle || return
    dat = m === s.dat
    detail = dat ? m.summary["detail"] : m.summary
    isnothing(detail) && return
    t = get(detail,"trajectory",nothing)
    isnothing(t) && return
    isnothing(get(t,"radialBlock","invalid")) || return
    dat && isnothing(m.trajectory_stamp) && return
    i = findfirst(e->e.id==m.selected,m.entries)
    isnothing(i) && return
    entry = m.entries[i]
    grid = dat ? detail["conversion"]["grid"] : detail["grid"]
    channels = dat ? detail["channels"] : first(detail["channels"])
    file = (; radial=true,spiral=get(t,"spiral",false),dat,fov=dat ? detail["conversion"]["fov"] : m.summary["fov"],dwell=get(t,"dwell",0.0),measurement=dat ? Int(detail["number"]) : 0,
            dims=Tuple(Int.(grid[1:2])),depth=1,channels=Int(channels),example=false,
            series=get(t,"series",nothing),provenance=get(t,"provenance",nothing),source=t["source"],profiles=t["np"],samples=t["ns"],variable=t["variable"])
    m.revision += 1
    d = s.demo
    d.file = file
    d.id += 1
    d.state = :running
    d.events = ["loading"]
    id,signature = d.id,m.trajectory_stamp
    d.task = @async compute_demo(s,id,file,entry;signature)
end

# Separate catalog and command namespace. DAT never reaches the MRD execution path.
function dat_command!(s,message)
    m = s.dat
    parts = split(message,':')
    length(parts)==3 && parts[1]=="dat" && parts[2]==string(m.revision) || return
    action = parts[3]
    select_geometry!(s,:dat,action in ("radial-confirmed","volume-direct","volume-zero") || startswith(action,"save-"))
    if action=="clear"
        stop_mrd!(m)
    elseif m.state==:loading
        return
    elseif action in ("volume-direct","volume-zero")
        m.state==:ready && s.demo.state==:idle || return
        d=m.summary["detail"]
        isnothing(d) && return
        v=d["volume"]
        xyz=get(d,"xyz",nothing)
        v["cart"] || (!isnothing(xyz) && external_binding(m.trajectory_stamp)) || return
        v["partial"]==(action=="volume-zero") || return
        i=findfirst(e->e.id==m.selected,m.entries)
        isnothing(i) && return
        grid=Int.(d["conversion"]["grid"])
        family=isnothing(xyz) ? "cartesian" : xyz["kind"]
        file=(;siemens3d=true,dat=true,example=false,measurement=d["number"],selection=v["selection"],
            zerofill=v["partial"],dwell=d["reversed"]==0 && !v["partial"] ? d["dwell"] : 0.0,dims=Tuple(grid[1:2]),depth=grid[3],channels=d["channels"],
            fov=d["conversion"]["fov"],family,profiles=d["profiles"],samples=d["samples"],
            key=Tuple(v["groups"][max(1,v["selection"])]["key"][1:3]),centers=d["centers"])
        m.revision+=1
        start_volume!(s,file,m.entries[i];signature=m.trajectory_stamp)
    elseif action=="radial-confirmed"
        run_radial!(s,m)
    elseif action=="refresh"
        m.scoped && return
        stop_mrd!(m)
        empty!(m.entries)
        try
            m.entries = file_catalog(m.root,(".dat",))
        catch err
            m.state = :failed
            m.error = err isa ArgumentError ? "count" : "folder"
        end
    else
        measurement = selection = 0
        id = action
        save = startswith(action,"save-")
        expected = m.trajectory_stamp
        attach = action=="attach" || (save && !isnothing(expected))
        frequency = nothing
        if action=="reopen"
            m.state==:ready && length(m.plans)==1 || return
            output = only(m.plans)
            output.stamp.size<=MRD_LIMIT || return
            stop_mrd!(s.mrd)
            s.mrd.root=m.root
            s.mrd.entries = [output]
            mrd_command!(s,"mrd:$(s.mrd.revision):$(output.id)")
            return
        elseif startswith(action,"group-")
            m.state==:ready || return
            detail=m.summary["detail"]
            isnothing(detail) && return
            selection=tryparse(Int,chopprefix(action,"group-"))
            !isnothing(selection) && selection in eachindex(detail["volume"]["groups"]) || return
            measurement=detail["number"]
            id=m.selected
        elseif action=="attach"
            m.state==:ready && isempty(m.plans) || return
            detail = m.summary["detail"]
            !isnothing(detail) && detail["conversion"]["block"]=="trajectory" || return
            measurement = detail["number"]
            id = m.selected
        elseif save
            m.state==:ready && isempty(m.plans) || return
            detail = m.summary["detail"]
            isnothing(detail) && return
            plan = detail["conversion"]
            isnothing(plan["block"]) || return
            selection=detail["volume"]["selection"]
            if external_binding(expected) && !haskey(detail,"xyz")
                expected = (;expected...,review=get(detail["trajectory"],"series",nothing))
            end
            if isnothing(plan["frequency"])
                occursin(r"^save-[1-9][0-9]{0,9}$",action) || return
                frequency = tryparse(Int,action[6:end])
                !isnothing(frequency) && frequency<=typemax(UInt32) || return
            else
                action=="save-protocol" || return
            end
            measurement = detail["number"]
            id = m.selected
        elseif startswith(action,"select-")
            m.state==:ready || return
            options = m.summary["measurements"]
            measurement = findfirst(i->action=="select-$i",eachindex(options))
            isnothing(measurement) && return
            options[measurement]["profiles"]>0 || return
            id = m.selected
        end
        i = findfirst(e->e.id==id,m.entries)
        isnothing(i) && return
        entry = m.entries[i]
        stop_mrd!(m;keep_worker=m.scoped && !save && id==m.selected && m.state==:ready)
        m.selected = id
        if !(0 < entry.stamp.size <= 4*1024^3)
            m.state,m.error = :failed,"limits"
            return
        end
        m.state = :loading
        rev = m.revision
        m.task = @async inspect_mrd(s,rev,entry;measurement,save,frequency,attach,expected,selection)
    end
end

# Called with the session lock held. Stale actions never select a new file.
function start_volume!(s,file,entry;signature=nothing)
    d=s.demo
    d.state==:idle || return
    d.file=file
    d.id+=1
    d.state=:running
    d.events=["loading"]
    id=d.id
    d.task=@async compute_demo(s,id,file,entry;signature)
end

function run_volume!(s,index;spiral=false)
    m=s.mrd
    m.state==:ready && s.demo.state==:idle && !isnothing(index) || return
    info=get(m.summary,"volume",nothing)
    isnothing(info) && return
    index in eachindex(info["reports"]) || return
    v=info["reports"][index]
    radial=get(v,spiral ? "spiral" : "radial",nothing)
    !isnothing(radial) && isnothing(radial["block"]) || return
    i=findfirst(e->e.id==m.selected,m.entries)
    isnothing(i) && return
    grid=m.summary["grid"]
    file=(;radial3d=!spiral,spiral3d=spiral,family=info["family"],example=false,dims=Tuple(grid[1:2]),depth=grid[3],
        fov=m.summary["fov"],mode=radial["mode"],profiles=radial[spiral ? "profiles" : "spokes"],samples=radial["ns"],
        channels=v["channels"],dwell=v["dwell"],bytes=radial["bytes"],group=index,unit=info["unit"],
        key=Tuple(m.summary["preparation"]["options"][index]["key"]))
    m.revision+=1
    start_volume!(s,file,m.entries[i])
end

function mrd_command!(s, message)
    m = s.mrd
    parts = split(message,':')
    length(parts)==3 && parts[1]=="mrd" && parts[2]==string(m.revision) || return
    id = parts[3]
    select_geometry!(s,:mrd,id in ("radial-confirmed","reconstruct") || startswith(id,"radial3d-") || startswith(id,"spiral3d-"))
    if id == "clear"
        stop_mrd!(m)
    elseif m.state == :loading
        return
    elseif startswith(id,"volume-") && m.state==:ready && !isnothing(get(m.summary,"volume",nothing))
        args=split(id,'-')
        length(args)==3 && args[2] in ("cycles/pixel","cycles/m","rad/pixel","rad/m","grid") &&
            args[3] in ("other","stars","spirals") || return
        index=findfirst(e->e.id==m.selected,m.entries)
        isnothing(index) && return
        entry=m.entries[index]
        stop_mrd!(m)
        m.selected=entry.id
        m.state=:loading
        rev=m.revision
        m.task=@async inspect_mrd(s,rev,entry;volume_args=String.(args[2:3]))
    elseif startswith(id,"spiral3d-")
        run_volume!(s,tryparse(Int,chopprefix(id,"spiral3d-"));spiral=true)
    elseif startswith(id,"radial3d-")
        run_volume!(s,tryparse(Int,chopprefix(id,"radial3d-")))
    elseif id=="radial-confirmed"
        run_radial!(s,m)
    elseif id == "reconstruct" && m.state == :ready && m.prepared > 0
        option = m.summary["preparation"]["options"][m.prepared]
        isnothing(option["block"]) || return
        index = findfirst(e -> e.id == m.selected,m.entries)
        isnothing(index) && m.selected != "example" && return
        entry = isnothing(index) ? nothing : m.entries[index]
        file = (; fov=m.summary["fov"], key=Tuple(Int.(option["key"])), dims=Tuple(Int.(m.summary["grid"][1:2])),
                depth=Int(m.summary["grid"][3]), channels=Int(option["preview"]["channels"]),
                centers=Tuple(Int.(option["preview"]["centers"])), example=isnothing(entry),
                dwell=get(option["preview"],"dwell",0.0))
        m.revision += 1
        d = s.demo
        d.file = file
        d.id += 1
        d.state = :running
        d.events = ["loading"]
        id = d.id
        d.task = @async compute_demo(s,id,file,entry)
    elseif id == "undo" && m.prepared != 0
        m.prepared = 0
        m.revision += 1
    elseif startswith(id,"prepare-") && m.state == :ready && m.prepared == 0
        group = tryparse(Int,chop(id; head=8,tail=0))
        isnothing(group) && return
        checkbounds(Bool,m.plans,group) && !isnothing(m.plans[group]) || return
        entry = findfirst(e -> e.id == m.selected,m.entries)
        if !isnothing(entry)
            source = m.entries[entry]
            unchanged = try
                checked_stamp(m.root,source.path) == source.stamp
            catch
                false
            end
            if !unchanged
                stop_mrd!(m)
                m.state, m.error = :failed, "changed"
                return
            end
        end
        m.prepared = group
        m.revision += 1
    elseif id == "refresh"
        m.scoped && return
        stop_mrd!(m)
        empty!(m.entries)
        try
            m.entries = file_catalog(m.root)
        catch err
            m.state = :failed
            m.error = err isa ArgumentError ? "count" : "folder"
        end
    else
        i = findfirst(e -> e.id == id,m.entries)
        isnothing(i) && id != "example" && return
        entry = isnothing(i) ? nothing : m.entries[i]
        stop_mrd!(m)
        m.selected = id
        if !isnothing(entry) && !(0 < entry.stamp.size <= MRD_LIMIT)
            m.state = :failed
            m.error = "limits"
            return
        end
        m.state = :loading
        rev = m.revision
        m.task = @async inspect_mrd(s,rev,entry)
    end
end
