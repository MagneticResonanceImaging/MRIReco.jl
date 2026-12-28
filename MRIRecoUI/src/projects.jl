# Settings are data. A project never supplies a path, an expression or an output destination.
include("project_runtime.jl")
const PROJECT_LIMIT = 192 * 1024
mutable struct ProjectSession
    revision::Int
    state::Symbol
    draft::Any
    recipe::Any
    handoff::Any
    paths::Dict{Int,String}
    task::Union{Task,Nothing}
end
ProjectSession()=ProjectSession(0,:empty,nothing,nothing,nothing,Dict{Int,String}(),nothing)
project_busy(p)=p.state in (:binding,:exporting,:replaying)
project_check(ok)=ok || throw(ArgumentError("Invalid reconstruction project"))

function project_slot!(slots,role,path,stamp)
    i=findfirst(x->x.path==path && x.role==role,slots)
    if isnothing(i)
        push!(slots,(;role,path,stamp))
        return length(slots)
    end
    project_check(slots[i].stamp==stamp)
    i
end

function project_nodes!(slots,path,number,tr)
    if tr isa AbstractString
        file=path*".$number.trajectory.csv"
        return project_slot!(slots,"trajectory",file,tr),String[]
    end
    project_slot!(slots,"trajectory",tr.path,tr.stamp),String.(tr.options)
end

function project_field!(slots,f)
    isnothing(f) && return nothing
    f.source=="csv" && push!(slots,(;role="field",path="",stamp=f.digest))
    (;f.source,f.unit,f.sign,f.echo,f.factor,f.uniform)
end

function solver_recipe!(slots,x)
    isnothing(x) && return nothing
    field=project_field!(slots,x.field)
    solver=(;x.method,x.iterations,x.l2,x.tv,x.nc,x.white,x.controls,field)
    x.method=="raw" || !haskey(x,:options) ? solver : (;solver...,x.options)
end

function project_draft(source,method,grid,channels,engine,device,slots;
                       group=Int[],options=String[],solver=nothing,rows=Any[],batch=nothing,gain=nothing,
                       route=source=="Echoes" ? "Batch" : "Direct")
    data=(;version=PROJECT_VERSION,runtime=project_runtime(route),julia=string(VERSION),engine,device,source,method,grid,channels,
           group,options,solver,rows,batch,gain)
    (;data,slots)
end

function capture_project!(s,result,iterative)
    d,w=s.demo,s.workspace
    p=w.project
    p.state==:replaying && return
    p.draft=nothing
    try
        slots=NamedTuple[]
        f=d.file
        options=String[]
        group=Int[]
        if isnothing(f)
            !isnothing(d.coils) && d.coils.imported && return
            source=isnothing(d.coils) ? "Phantom" : "Coils"
            if !isnothing(d.lab)
                options=string.(collect(values(d.lab)))
            end
            nc=isnothing(d.coils) ? 1 : d.coils.count
            grid=source=="Phantom" ? PHANTOM_SHAPE : (128,128,1)
        else
            nc=f.channels
            grid=(f.dims...,f.depth)
            native=get(f,:dat,false)
            m=native ? s.dat : s.mrd
            source=f.example ? "Example" : native ? "Siemens" : "MRD"
            group=native ? [f.measurement] : collect(get(f,:key,()))
            if !f.example
                e=only(filter(e->e.id==m.selected,m.entries))
                if !native && m.root==w.stage
                    a=w.adapter
                    a.kind in ("K-space","Array") || return
                    source=a.kind
                    e=only(r.entry for r in w.rows if r.number==a.number)
                    options=copy(a.options)
                    if source=="K-space"
                        push!(options,a.selection)
                    elseif options[1]!="cartesian"
                        return
                    end
                end
                project_slot!(slots,"signal",e.path,string(e.stamp))
                if native
                    _,options=project_nodes!(slots,e.path,f.measurement,trajectory_payload(m.trajectory_stamp))
                elseif source=="K-space" && options[1]!="cartesian"
                    tr=w.ktraj
                    project_slot!(slots,"trajectory",tr.path,string(tr.sig))
                end
            end
        end
        solver=solver_recipe!(slots,isnothing(iterative) ? nothing : iterative.settings)
        method=isnothing(solver) ? (nc==1 ? "Direct" : "RSS") :
               solver.method=="raw" ? "Corrected-RSS" : iterative_label(solver)
        device=isnothing(iterative) ? ("fallback" in d.events ? "CPU fallback" : "cuda" in d.events ? "CUDA GPU" : "CPU") : iterative.device
        p.draft=project_draft(source,method,grid,nc,result.versions,device,slots;group,options,solver,
            route=isnothing(iterative) ? "Direct" : iterative.stats["route"])
    catch
        # An unsupported source cannot prevent private reconstruction or saving.
        p.draft=nothing
    end
end

function capture_echoes!(s,inputs,c,r)
    p=s.workspace.project
    p.state==:replaying && return
    p.draft=nothing
    try
        slots=NamedTuple[]
        rows=map(inputs) do x
            signal=project_slot!(slots,"signal",x.path,x.signature)
            trajectory,options=project_nodes!(slots,x.path,x.measurement,x.trajectory)
            (;signal,trajectory,x.measurement,x.te,options)
        end
        batch=(;c.shared,c.percentile,c.iterations,c.weight,c.cg,c.inner,c.registration)
        isnothing(get(c,:joint,nothing)) || (batch=(;batch...,c.joint))
        hasproperty(c,:mapSpec) && (batch=(;batch...,c.mapSpec,mapHashes=r["mapHashes"]))
        p.draft=project_draft("Echoes",c.method,r["grid"],r["channels"],r["engine"],r["device"],slots;
                              rows,batch,gain=r["scale"]["gain"],route=isnothing(get(r,"stats",nothing)) ? "Batch" : r["stats"]["route"])
    catch
        p.draft=nothing
    end
end

function project_digest(path,role)
    if role=="field"
        project_check(filesize(path)<=FIELD_LIMIT)
        return bytes2hex(SHA.sha256(strip(read(path,String))))
    end
    open(io->bytes2hex(SHA.sha256(io)),path)
end

function freeze_project(draft)
    files=map(enumerate(draft.slots)) do (i,x)
        if x.role=="field"
            ext,digest=".csv",x.stamp
        else
            same()=string(checked_stamp(dirname(x.path),x.path))==x.stamp
            project_check(same())
            ext=InputProbe.tag(x.path,x.role)
            draft.data.source=="MRD" && x.role=="signal" && (ext=".mrd")
            digest=project_digest(x.path,x.role)
            project_check(same())
        end
        (;alias="input$i",x.role,ext,digest)
    end
    parse_project(JSON.json((;draft.data...,files)))
end

function verify_input(spec,path)
    project_check(isfile(path) && !islink(path))
    path=realpath(path)
    st=checked_stamp(dirname(path),path)
    project_check(!isnothing(st) && 0<st.size<=4*1024^3)
    tag=InputProbe.tag(path,spec["role"])
    project_check(tag==spec["ext"] || (tag==".jld2" && spec["ext"] in (".mrd",".h5",".hdf5",".mat")))
    project_check(project_digest(path,spec["role"])==spec["digest"] && checked_stamp(dirname(path),path)==st)
    (;path,st)
end


function project_keys(a,allowed)
    project_check(a isa AbstractDict && Set(keys(a))==Set(split(allowed)))
end
pint(n,lo,hi)=n isa Integer && !(n isa Bool) && lo<=n<=hi
pnum(n,lo,hi)=n isa Real && !(n isa Bool) && isfinite(n) && lo<=n<=hi
include("volume_projects.jl")

function project_options(a;volume=false)
    project_check(a isa AbstractVector && length(a)<=(volume ? 18 : 17))
    for t in a
        project_check(t isa String && length(t)<=100)
        volume && (t in ("xyz","stars","spirals","g3s","g3r","stack","cones","full","out","kz","z","ktraj_adc_z") ||
            occursin(r"^(?:[xyz]{3}[+-]{3}|(?:#[0-9]{1,2}|k?[xyz]|ktraj_adc_[xyz])(?:,(?:#[0-9]{1,2}|k?[xyz]|ktraj_adc_[xyz])){1,2})$",t)) && continue
        t in ("","cartesian","radial","spiral","nominal","measured","explicit","confirmed",
              "cycles/m","cycles/pixel","rad/m","rad/pixel","grid","auto","sample","profile",
              "dn-sample","dn-profile","nd-sample","nd-profile") && continue
        occursin(r"^(?:[spzc]{2,4}|[dsp]{3}|(?:xy|yx)[+-]{0,2}|(?:#\d{1,2}|kx|ky|x|y|ktraj_adc_x|ktraj_adc_y|ktraj|ktraj_adc|trajectory|nodes|kspace)(?:,(?:#\d{1,2}|ky|y|ktraj_adc_y))?)$",t) && continue
        n=tryparse(Float64,t)
        project_check(occursin(r"^[0-9.eE+-]{1,32}$",t) && pnum(n,0,1e10))
    end
end

function project_batch(r)
    b=r["batch"]
    shared=get(b,"shared",true)
    project_check(shared isa Bool)
    project_keys(b,"percentile iterations weight cg inner registration"*(haskey(b,"shared") ? " shared" : "")*(haskey(b,"joint") ? " joint" : "")*(haskey(b,"mapSpec") ? " mapSpec mapHashes" : ""))
    fields=string.([r["method"],b["percentile"],b["iterations"],b["weight"],b["cg"],b["inner"]])
    spec=join([shared ? "$i/$(x["measurement"])/$(x["te"])/ms" : "$i/$(x["measurement"])" for (i,x) in enumerate(r["rows"])],",")
    if haskey(b,"joint")
        j=b["joint"]
        project_keys(j,"model beta tol")
        project_check(shared && r["version"]==PROJECT_VERSION && pnum(j["beta"],0,1) && pnum(j["tol"],1e-8,0.1))
        temporal_spec(j["model"],length(r["rows"]))
        spec="joint/$(j["beta"])/$(j["tol"])/$(j["model"])/same-region|"*spec
    end
    push!(fields,shared ? spec : "independent|"*spec)
    a=b["registration"]
    if !isnothing(a)
        names="guide limit tolerance minimum steps iterations cg inner weight"
        project_keys(a,names)
        project_check(a["guide"] in ("CS-TV","selected") && all(k->pnum(a[k],0,10000),split(names)[2:end]))
        push!(fields,"same-region/"*join([a[k] for k in split(names)],"/"))
    end
    project_check(all(k->pnum(b[k],0,100),split("percentile iterations weight cg inner")))
    if haskey(b,"mapSpec")
        policy=echo_maps(b["mapSpec"])
        hashes=b["mapHashes"]
        n=(policy.coils=="csv")+(policy.mode=="shared" ? 1 : policy.mode=="each" ? length(r["rows"]) : 0)
        project_check(hashes isa AbstractVector && length(hashes)==n && all(x->occursin(r"^[a-f0-9]{64}$",x),hashes))
        push!(fields,b["mapSpec"])
        return (;first(echo_config(fields,"000"))...,mapHashes=hashes)
    end
    first(echo_config(fields,"000"))
end

function validate_solver(x,r)
    if isnothing(x)
        project_check(r["method"]==(r["channels"]==1 ? "Direct" : "RSS"))
        return
    end
    project_keys(x,"method iterations l2 tv nc white controls field"*(haskey(x,"options") ? " options" : ""))
    project_check(x["method"] in ("smooth","reference","estimated","espirit","raw") &&
        pint(x["iterations"],1,50) && pnum(x["l2"],0,1) && pint(x["nc"],2,r["channels"]) && x["white"] isa Bool)
    t=x["tv"]
    if !isnothing(t)
        project_keys(t,"cg inner")
        project_check(pint(t["cg"],1,20) && pint(t["inner"],1,50) && x["l2"]>0 && 2<=x["iterations"]<=20)
    end
    pnp=wavelet=false
    if haskey(x,"options")
        project_check(r["version"]==PROJECT_VERSION && x["method"]!="raw")
        opt=x["options"]
        project_keys(opt,"weighting normalization penalty")
        checked=plan_options(opt["weighting"],opt["normalization"],opt["penalty"],!isnothing(t),r["grid"][1:2])
        wavelet=checked.penalty=="wavelet"
        pnp=checked.penalty=="pnp"
    end
    project_check(r["method"]==(x["method"]=="raw" ? "Corrected-RSS" : isnothing(t) ? "CG-SENSE" : pnp ? "PnP" : wavelet ? "CS-Wavelet" : "CS-TV"))
    c=x["controls"]
    project_keys(c,"tol rho innerTol absTol")
    pnp && project_check(x["l2"]<=2*c["rho"])
    project_check(all(k->pnum(c[k],0,100),keys(c)))
    field_config(join([c[String(k)] for k in keys(DEFAULT_CONTROLS)],"|"),nothing)
    f=x["field"]
    project_check(x["method"]!="raw" || (!isnothing(f) && isnothing(t)))
    if !isnothing(f)
        project_keys(f,"source unit sign echo factor uniform")
        project_check(f["source"] in ("uniform","csv") && f["unit"] in ("Hz","rad/s") &&
          pint(f["sign"],-1,1) && f["sign"]!=0 && pnum(f["echo"],0,65535) && pnum(f["factor"],0,10))
        pair=f["uniform"]
        project_check(f["source"]=="csv" ? isnothing(pair) :
            pair isa AbstractVector && length(pair)==2 && all(y->pnum(y,-1e9,1e9),pair))
    end
end

function parse_project(text)
    project_check(0<sizeof(text)<=PROJECT_LIMIT && isvalid(text) && !occursin('\\',text))
    depth=0
    for ch in text
        depth+=ch in ('{','[') ? 1 : ch in ('}',']') ? -1 : 0
        project_check(0<=depth<=8)
    end
    r=JSON.parse(text)
    current=r["version"]===PROJECT_VERSION
    volume=r["version"]===2 || (current && haskey(r,"volume"))
    project_keys(r,"version julia engine device source method grid channels group options solver rows batch gain files"*
        (volume ? " volume" : "")*(current ? " runtime" : ""))
    current && validate_runtime(r["runtime"])
    project_check((current || volume || r["version"]===1) && occursin(r"^\d+\.\d+\.\d+$",r["julia"]) &&
        occursin(r"^(?:MRIReco )?\d+\.\d+\.\d+(?: · FFTW \d+\.\d+\.\d+)?$",r["engine"]) &&
        r["device"] in ("CPU","CUDA GPU","CPU fallback"))
    source=r["source"]
    project_check((volume || source in ("Phantom","Coils","MRD","Example","Siemens","Array","K-space","Echoes")) &&
        r["grid"] isa AbstractVector && length(r["grid"])==3 && all(n->pint(n,1,65536),r["grid"]) &&
        pint(r["channels"],1,64) && r["group"] isa AbstractVector && length(r["group"])<=3 &&
        all(x->pint(x,0,65535),r["group"]))
    if source=="Phantom" && !isempty(r["options"])
        project_check(r["options"] isa AbstractVector && all(x->x isa String,r["options"]))
        lab_options(r["options"])
    else
        project_options(r["options"];volume)
    end
    files=r["files"]
    project_check(files isa AbstractVector && length(files)<=201 && r["rows"] isa AbstractVector)
    for (i,f) in enumerate(files)
        project_keys(f,"alias role ext digest")
        project_check(f["alias"]=="input$i" && f["role"] in ("signal","trajectory","field") &&
          f["ext"] in (".dat",".mrd",".h5",".hdf5",".c64",".npz",".npy",".mat",".jld2",".csv") &&
          occursin(r"^[a-f0-9]{64}$",f["digest"]))
    end
    volume && return validate_volume_project(r)
    if source=="Echoes"
        project_check(r["method"] in ("RSS","CG-SENSE","CS-TV"))
        project_check(2<=length(r["rows"])<=100 && isnothing(r["solver"]) &&
            isempty(r["options"]) && isempty(r["group"]))
        shared=get(r["batch"],"shared",true)
        gain=r["gain"]
        project_check(shared ? pnum(gain,0,1e100) : gain isa AbstractVector &&
            length(gain)==length(r["rows"]) && all(g->pnum(g,0,1e100) && g>0,gain))
        for row in r["rows"]
            project_keys(row,"signal trajectory measurement te options")
            project_options(row["options"])
            project_check(length(row["options"]) in (0,11) && pint(row["measurement"],1,64) && (shared ? pnum(row["te"],0,1e6) : isnothing(row["te"])))
            for k in ("signal","trajectory")
                project_check(pint(row[k],1,length(files)) && files[row[k]]["role"]==k)
            end
        end
        project_check(allunique([(row["signal"],row["measurement"]) for row in r["rows"]]))
        project_check(Set(i for row in r["rows"] for i in (row["signal"],row["trajectory"]))==Set(eachindex(files)))
        project_batch(r)
    else
        project_check(isnothing(r["batch"]) && isempty(r["rows"]) && isnothing(r["gain"]))
        source=="Phantom" && project_check(r["grid"]==collect(PHANTOM_SHAPE) && r["channels"]==1 && isempty(r["group"]))
        source=="Coils" && project_check(r["grid"]==[COIL_GRID[1],COIL_GRID[2],1] && r["channels"]==COIL_GRID[3] && isempty(r["group"]))
        validate_solver(r["solver"],r)
        roles=source in ("Phantom","Coils","Example") ? String[] : ["signal"]
        opts=r["options"]
        if source=="Siemens"
            project_check(length(r["group"])==1 && length(opts) in (0,11))
            push!(roles,"trajectory")
        elseif source in ("Array","K-space")
            project_check(length(opts)==(source=="Array" ? 12 : 17))
            opts[1]!="cartesian" && push!(roles,"trajectory")
        else
            project_check(source=="Phantom" || isempty(opts))
        end
        x=r["solver"]
        !isnothing(x) && !isnothing(x["field"]) && x["field"]["source"]=="csv" && push!(roles,"field")
        project_check(roles==[f["role"] for f in files])
    end
    r
end

# Replay calls the same preparation, calibration and reconstruction jobs as the UI.
# The controller lock is held only for transitions, never while waiting for a worker.
function project_step(fn,s)
    lock(s.lock) do
        project_check(!s.stopping)
        fn()
    end
end

function replay_controls(x,files)
    settings=get(x,"controls",x)
    controls=Any[settings[String(k)] for k in keys(DEFAULT_CONTROLS)]
    f=x["field"]
    if !isnothing(f)
        raw=f["source"]=="csv" ? strip(read(last(files).path,String)) : join(f["uniform"],",")
        append!(controls,[f["source"],f["unit"],f["sign"],f["echo"],"registered",f["factor"],raw])
    end
    join(controls,"|")
end

function replay_solver!(s,x,files)
    if x["method"]=="espirit"
        project_step(s) do
            calibration_request(s,s.controller,join(("espirit",s.demo.id,s.calibration.revision,x["nc"],Int(x["white"])),":"))
        end
        wait(s.calibration.task)
        project_check(s.calibration.state==:ready)
    end
    t=x["tv"]
    mode=x["method"]=="raw" ? "rss" : isnothing(t) ? "cg" : "tv"
    args=Any[mode,s.demo.id,s.sense.revision,s.calibration.revision,x["method"],x["iterations"],x["l2"]]
    isnothing(t) || append!(args,[t["cg"],t["inner"]])
    controls=replay_controls(x,files)
    if haskey(x,"options")
        p=x["options"]
        controls="plan/$(p["weighting"])/$(p["normalization"])/$(p["penalty"])|"*controls
    end
    project_step(s) do
        sense_request(s,s.controller,"model:"*join(args,":")*"|"*controls)
        project_check(s.sense.state==:running)
    end
    wait(s.sense.task)
    project_check(s.sense.state==:ready)
    s.sense.result.image.volume
end

function project_binding(file,opts)
    (;file.path,sig=file.st,options=String.(opts),series=(;axis="",value=nothing,unit="",share=false))
end

function replay_echoes!(s,r,files,formats)
    w=s.workspace
    inputs=map(enumerate(r["rows"])) do (i,x)
        f=files[x["signal"]]
        tr=project_binding(files[x["trajectory"]],x["options"])
        (;f.path,signature=string(f.st),file=i,measurement=x["measurement"],te=x["te"],trajectory=trajectory_payload(tr))
    end
    paths=unique(getproperty.(inputs,:path))
    selection=selected_inputs(paths,false)
    cfg=(;project_batch(r)...,formats,dicom=nothing)
    revision=project_step(s) do
        install_selection!(s,(;selection...,report=(;selection.report...,folder=true)))
        w.revision+=1
        w.state=:busy
        w.revision
    end
    run_echoes(s,revision,cfg,inputs)
    job=w.series.job
    project_check(job.state=="ready" && job.result["grid"]==r["grid"] && job.result["channels"]==r["channels"])
    job.result
end

function replay_input!(s,r,files)
    source=r["source"]
    m,w=s.mrd,s.workspace
    v=get(r,"volume",nothing)
    if source=="Practice"
        project_step(s) do
            demo_command!(s,"demo:$(s.demo.id):"*join(r["options"],":"))
            project_check(s.demo.state==:running)
        end
    elseif source in ("Phantom","Coils")
        project_step(s) do
            suffix=isempty(r["options"]) ? "" : ":"*join(r["options"],":")
            demo_command!(s,(source=="Coils" ? "coils:" : "demo:")*string(s.demo.id)*suffix)
        end
    else
        if source=="Example"
            project_step(s) do
                mrd_command!(s,"mrd:$(m.revision):example")
            end
        else
            f=first(files)
            selection=selected_inputs([f.path],false)
            row=only(selection.rows)
            project_check(row.kind==source && row.entry.stamp==f.st)
            opts=String.(r["options"])
            tr=source=="K-space" && first(opts)!="cartesian" ? trajectory_candidate([files[2].path]) : nothing
            project_step(s) do
                w.revision+=1
                install_selection!(s,(;selection...,report=(;selection.report...,folder=true)))
                if source=="Siemens"
                    m=s.dat
                    m.selected=row.entry.id
                    m.state=:loading
                    m.candidate=(;preview=nothing,shared=false)
                    attach=isnothing(v) || !isempty(opts)
                    expected=attach ? project_binding(files[2],opts) : nothing
                    measurement=isnothing(v) ? only(r["group"]) : v["measurement"]
                    group=isnothing(v) ? 0 : v["selection"]
                    m.task=@async inspect_mrd(s,m.revision,row.entry;measurement,attach,expected,selection=group)
                elseif source=="MRD"
                    open_row!(s,row)
                else
                    isnothing(tr) || (w.ktraj=tr)
                    prepare_array!(s,row,opts)
                    project_check(w.state==:busy)
                end
                w.target=""
            end
            if source in ("K-space","Array")
                wait(w.task)
                project_check(w.state==:ready && !isnothing(w.stage))
            end
        end
        wait(m.task)
        if !isnothing(v) && source!="Siemens" && v["family"]!="cartesian"
            project_step(s) do
                project_check(m.state==:ready)
                mrd_command!(s,join(("mrd",m.revision,"volume-"*v["unit"]*"-"*v["encoding"]),":"))
            end
            wait(m.task)
        end
        project_step(s) do
            project_check(m.state==:ready)
            if !isnothing(v) && source=="Siemens"
                dat_command!(s,"dat:$(m.revision):"*(v["zerofill"] ? "volume-zero" : "volume-direct"))
            elseif !isnothing(v) && v["family"]!="cartesian"
                i=findfirst(o->o["key"]==r["group"],m.summary["preparation"]["options"])
                run_volume!(s,i;spiral=v["family"]=="spiral")
            elseif source=="Siemens" || isempty(r["group"])
                run_radial!(s,m)
            else
                i=findfirst(o->o["key"]==r["group"],m.summary["preparation"]["options"])
                project_check(!isnothing(i))
                mrd_command!(s,"mrd:$(m.revision):prepare-$i")
                mrd_command!(s,"mrd:$(m.revision):reconstruct")
            end
            project_check(s.demo.state==:running)
        end
    end
    wait(s.demo.task)
    d=s.demo
    project_check(d.state==:ready)
    if !isnothing(d.file)
        project_check([d.file.dims...,d.file.depth]==r["grid"] && d.file.channels==r["channels"])
    end
    if !isnothing(v)
        f=d.file
        family=get(f,:spiral3d,false) ? "spiral" : get(f,:radial3d,false) ? "radial" : get(f,:family,"cartesian")
        project_check(collect(get(f,:key,()))==r["group"] && family==v["family"] &&
            all(isapprox.(collect(f.fov),v["fov"];rtol=1e-6)))
    end
    d.result.volume
end

function replay_bound!(s,r,paths;save=false,reviewed=false)
    check_project_engine(r,reviewed)
    project_check(length(paths)==length(r["files"]))
    files=[verify_input(f,paths[i]) for (i,f) in enumerate(r["files"])]
    w=s.workspace
    old=w.formats
    formats=save ? "100" : "000"
    before=copy(w.saves)
    project_step(s) do
        project_check(s.demo.state!=:running && w.state!=:busy)
        reset_calibration!(s.calibration)
        reset_sense!(s.sense)
        clear_comparison!(s.comparison)
        invalidate!(s.demo)
        w.dicom=nothing
        w.formats="000"
    end
    try
        r["source"]=="Echoes" && return replay_echoes!(s,r,files,formats)
        result=replay_input!(s,r,files)
        if !isnothing(r["solver"])
            project_step(()->w.formats=formats,s)
            result=haskey(r,"volume") ? replay_volume_solver!(s,r["solver"],files) : replay_solver!(s,r["solver"],files)
        elseif save
            project_step(s) do
                w.formats=formats
                queue_output!(s,s.demo.result)
            end
        end
        if save && !(r["source"] in ("Phantom","Example","Coils","Practice"))
            foreach(wait,copy(w.writers))
            project_check(!isempty(w.saves) && w.saves!=before && last(w.saves).state=="saved")
        end
        result
    finally
        lock(()->w.formats=old,s.lock)
    end
end

"""Replay a versioned JSON project with local files in alias order. Private saving is opt-in."""
function replay_project(file,paths=String[];save=false,check_cuda=get(ENV,"MRIRECOUI_CUDA","auto")!="off")
    project_check(0<filesize(file)<=PROJECT_LIMIT)
    r=parse_project(read(file,String))
    check_project_engine(r,false)
    s=serve(open_browser=false,check_cuda=check_cuda)
    try
        s.workspace.project.state=:replaying
        replay_bound!(s,r,paths;save)
    finally
        close(s)
    end
end

function project_available(s)
    s.workspace.state!=:busy && s.demo.state!=:running && s.dat.state!=:loading &&
        s.mrd.state!=:loading && s.sense.state!=:running && s.calibration.state!=:running &&
        all(istaskdone,s.workspace.writers)
end
function project_snapshot(s,owner)
    p=s.workspace.project
    if owner && !isnothing(p.recipe) && isnothing(p.handoff)
        document=JSON.json(p.recipe)
        p.handoff=(;document,script=project_script(document),changes=project_changes(p.recipe))
    end
    (;p.revision,p.state,integrated=INTEGRATED,available=project_available(s) && !project_busy(p),
      latest=isnothing(p.draft) ? nothing : (;p.draft.data.method,p.draft.data.source),
      handoff=owner ? p.handoff : nothing,bound=collect(keys(p.paths)))
end

function project_command!(s,message)
    p=s.workspace.project
    parts=split(message,':';limit=4)
    length(parts)>=3 && parts[2]==string(p.revision) && !project_busy(p) && project_available(s) || return
    action=parts[3]
    p.revision+=1
    action in ("reset","open","export") && (p.handoff=nothing)
    if action=="reset"
        p.state=:empty
        p.recipe=nothing
        empty!(p.paths)
    elseif action=="open" && length(parts)==4
        p.recipe=nothing
        empty!(p.paths)
        p.state=:invalid
        try
            p.recipe=parse_project(parts[4])
            p.state=:opened
        catch
        end
    elseif action=="export" && !isnothing(p.draft)
        draft=p.draft
        p.recipe=nothing
        empty!(p.paths)
        p.state=:exporting
        p.task=@async begin
            frozen=try freeze_project(draft) catch; nothing end
            lock(s.lock) do
                p.recipe=frozen
                p.state=isnothing(frozen) ? :unsupported : :exported
                p.revision+=1
            end
        end
    elseif action=="bind" && !isnothing(p.recipe) && length(parts)==4
        i=tryparse(Int,parts[4])
        files=p.recipe["files"]
        !isnothing(i) && i in eachindex(files) || return
        delete!(p.paths,i)
        p.state=:binding
        w=s.workspace
        w.picking=true
        p.task=@async begin
            file=try
                proc=lock(s.lock) do
                    s.stopping && error("Session closed")
                    w.process=open(pipeline(picker_command(false);stderr=devnull),"r")
                end
                path=try
                    only(readlines(proc))
                finally
                    close(proc)
                end
                verify_input(files[i],path)
            catch
                nothing
            finally
                lock(s.lock) do
                    w.process=nothing
                    w.picking=false
                end
            end
            lock(s.lock) do
                isnothing(file) || (p.paths[i]=file.path)
                p.state=isnothing(file) ? :mismatch : :bound
                p.revision+=1
            end
        end
    elseif action in ("replay","reviewed") && length(parts)==4 && parts[4] in ("view","save") &&
           !isnothing(p.recipe) && length(p.paths)==length(p.recipe["files"])
        p.state=:replaying
        p.task=@async begin
            outcome=try
                replay_bound!(s,p.recipe,p.paths;save=parts[4]=="save",reviewed=action=="reviewed")
                :complete
            catch
                :failed
            end
            lock(s.lock) do
                p.state=outcome
                p.revision+=1
            end
        end
    end
end
