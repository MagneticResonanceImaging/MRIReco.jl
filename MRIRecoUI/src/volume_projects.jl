# Volume projects are declarative. No filenames, arbitrary expressions or voxel payloads.
function volume_method(f,x)
    isnothing(x) && return f.channels==1 ? "Direct" : "RSS"
    haskey(x,:echoes) && return iszero(x.beta) && get(x,:model,"full")=="full" ? "Independent-CG" : "Joint-CG"
    x.method=="cg" ? "CG-SENSE" : x.method=="tv" ? "CS-TV" : "Calibrated-RSS"
end

function volume_draft(s,x,device;route="Direct")
    d,w=s.demo,s.workspace
    f=d.file
    slots=NamedTuple[]
    native=get(f,:siemens3d,false)
    m=native ? s.dat : s.mrd
    opts=String[]
    source=f.example ? "Practice" : native ? "Siemens" : "MRD"
    family=get(f,:spiral3d,false) ? "spiral" : get(f,:radial3d,false) ? "radial" :
           native ? f.family : "cartesian"
    if f.example
        opts=volume_arguments(f)
    else
        entry=only(filter(e->e.id==m.selected,m.entries))
        if !native && m.root==w.stage
            a=w.adapter
            project_check(a.kind in ("K-space","Array"))
            source=a.kind
            entry=only(r.entry for r in w.rows if r.number==a.number)
            opts=copy(a.options)
            if source=="K-space"
                push!(opts,a.selection)
                first(opts)=="xyz" && push!(opts,string(f.depth))
            end
        end
        project_slot!(slots,"signal",entry.path,string(entry.stamp))
        if native && family!="cartesian"
            _,opts=project_nodes!(slots,entry.path,f.measurement,trajectory_payload(m.trajectory_stamp))
        elseif source=="K-space" && first(opts)!="cartesian"
            tr=w.ktraj
            project_slot!(slots,"trajectory",tr.path,string(tr.sig))
        end
    end
    solver=if !isnothing(x)
        field=project_field!(slots,x.field)
        echoes=[(;e.i,e.contrast,e.te) for e in get(x,:echoes,())]
        (;x.method,x.rank,x.passes,x.cutoff,x.white,x.iterations,x.weight,x.cg,x.inner,x.density,
            x.diters,x.kernel,x.os,x.accuracy,x.tol,x.rho,x.innerTol,x.absTol,field,echoes,beta=get(x,:beta,0),model=get(x,:model,"full"))
    end
    group=collect(get(f,:key,()))
    volume=(;family,unit=get(f,:unit,""),encoding=native ? "" : get(f,:family,""),
        measurement=get(f,:measurement,0),selection=get(f,:selection,0),zerofill=get(f,:zerofill,false),
        fov=collect(f.fov))
    draft=project_draft(source,volume_method(f,x),(f.dims...,f.depth),f.channels,d.result.versions,device,slots;
        group,options=opts,solver,route)
    (;data=(;draft.data...,volume),slots)
end

function validate_volume_project(r)
    v,x,source,opts=r["volume"],r["solver"],r["source"],r["options"]
    project_keys(v,"family unit encoding measurement selection zerofill fov")
    project_check(source in ("MRD","Siemens","Practice","Array","K-space") &&
        r["grid"][3]>1 && length(r["group"])==(source=="Practice" ? 0 : 3) &&
        isempty(r["rows"]) && isnothing(r["batch"]) && isnothing(r["gain"]) &&
        v["family"] in ("cartesian","radial","spiral") &&
        v["unit"] in ("","cycles/pixel","cycles/m","rad/pixel","rad/m","grid") &&
        v["encoding"] in ("","other","stars","spirals") &&
        v["fov"] isa AbstractVector && length(v["fov"])==3 && all(a->pnum(a,1e-9,1e5),v["fov"]) &&
        pint(v["selection"],0,1024) && pint(v["measurement"],0,65535) && v["zerofill"] isa Bool)
    if source!="Siemens"
        project_check(v["measurement"]==v["selection"]==0 && !v["zerofill"])
    end
    if source in ("MRD","Array","K-space") && v["family"]!="cartesian"
        project_check(!isempty(v["unit"]) && !isempty(v["encoding"]))
    else
        project_check(isempty(v["unit"]) && isempty(v["encoding"]))
    end
    roles=source=="Practice" ? String[] : ["signal"]
    if source=="Siemens"
        project_check(v["measurement"]>0 && length(opts)==(v["family"]=="cartesian" ? 0 : 12))
        isempty(opts) || push!(roles,"trajectory")
    elseif source=="K-space"
        project_check(length(opts)==(first(opts)=="xyz" ? 18 : 17))
        first(opts)=="cartesian" || push!(roles,"trajectory")
    elseif source=="Practice"
        project_check(first(opts) in ("g3s","g3r") && length(opts)==(first(opts)=="g3s" ? 6 : 4))
    else
        project_check(length(opts)==(source=="Array" ? 12 : 0))
    end
    method=r["channels"]==1 ? "Direct" : "RSS"
    if !isnothing(x)
        project_keys(x,"method rank passes cutoff white iterations weight cg inner density diters kernel os accuracy tol rho innerTol absTol field echoes beta"*(haskey(x,"model") ? " model" : ""))
        project_check(x["method"] in ("cg","tv","rss") && x["density"] in ("geometry","iterative") &&
            x["white"] isa Bool && pint(x["rank"],2,r["channels"]) &&
            all(k->pnum(x[k],0,100),split("passes cutoff iterations weight cg inner diters kernel os accuracy tol rho innerTol absTol beta")))
        method=Dict("cg"=>"CG-SENSE","tv"=>"CS-TV","rss"=>"Calibrated-RSS")[x["method"]]
        fld=x["field"]
        if !isnothing(fld)
            project_keys(fld,"source unit sign echo factor uniform")
            project_check(fld["source"] in ("csv","uniform") && fld["unit"] in ("Hz","rad/s") &&
                fld["sign"] in (-1,1) && pnum(fld["echo"],0,65535) && pnum(fld["factor"],0,10))
            if fld["source"]=="csv"
                project_check(isnothing(fld["uniform"]))
                push!(roles,"field")
            else
                project_check(fld["uniform"] isa AbstractVector && length(fld["uniform"])==2 &&
                    all(a->pnum(a,-1e6,1e6),fld["uniform"]))
            end
        end
        es=x["echoes"]
        project_check(es isa AbstractVector)
        model=get(x,"model","full")
        isempty(es) && project_check(iszero(x["beta"]) && model=="full")
        if !isempty(es)
            project_check(2<=length(es)<=8 && x["method"]=="cg" && isnothing(fld) && !x["white"] &&
                source=="MRD" && x["beta"]<=1)
            for e in es
                project_keys(e,"i contrast te")
                project_check(pint(e["i"],1,256) && pint(e["contrast"],0,65535) && pnum(e["te"],1e-6,10000))
            end
            project_check(allunique(e["i"] for e in es) && all(>(0),diff([e["te"] for e in es])))
            temporal_spec(model,length(es))
            method=iszero(x["beta"]) && model=="full" ? "Independent-CG" : "Joint-CG"
        end
    end
    project_check(method==r["method"] && roles==[f["role"] for f in r["files"]])
    r
end

function replay_volume_solver!(s,x,files)
    opts=Any[x[k] for k in split("method rank passes cutoff white iterations weight cg inner density diters kernel")]
    opts[5]=Int(opts[5])
    controls=replay_controls(x,files)
    spec=join(opts,",")*";"*join((x["os"],x["accuracy"]),",")*";"*controls
    es=x["echoes"]
    if !isempty(es)
        spec*="~confirmed,"*string(x["beta"])*"/"*get(x,"model","full")*","*join((string(e["i"],"=",e["te"]) for e in es),",")
    end
    project_step(s) do
        opt=sense_options(s)
        project_check(opt.block=="volume" && all(e->any(c->c.i==e["i"] && c.contrast==e["contrast"],opt.contrasts),es))
        volume_sense!(s,["vol"],["vol",spec],opt)
        project_check(s.sense.state==:running)
    end
    wait(s.sense.task)
    project_check(s.sense.state==:ready)
    s.sense.result.image
end
