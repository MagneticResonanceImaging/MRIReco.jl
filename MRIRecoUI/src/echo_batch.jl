# Filename evidence is a suggestion only. Do not expose the full basename.
function echo_hint(path)
    hits=collect(eachmatch(r"(?i)TE[_ -]?(\d+(?:[.,]\d+)?)\s*(us|µs|μs|ms|s)(?![a-z])",basename(path)))
    length(hits)==1 || return
    value=tryparse(Float64,replace(hits[1][1],','=>'.'))
    unit=lowercase(hits[1][2])
    isnothing(value) || !isfinite(value) || value<=0 ? nothing :
        (;value,unit=unit in ("ms","s") ? unit : "us")
end

function echo_config(fields,formats)
    mapSpec=isempty(fields) ? "" : last(fields)
    policy=length(fields)>=8 && startswith(last(fields),"maps/") ? echo_maps(last(fields)) : nothing
    isnothing(policy) || (fields=fields[1:end-1])
    length(fields) in (7,8) || error("Invalid batch")
    method,p,it,w,cg,inner,spec = fields[1:7]
    registration = if length(fields)==8
        options=split(fields[8],'/')
        length(options)==10 && first(options)=="same-region" || error("Confirm region")
        guide=String(options[2])
        limit,tolerance,minimum=parse.(Float64,options[3:5])
        steps,iterations,cgit,innerit=parse.(Int,options[6:9])
        weight=parse(Float64,options[10])
        guide in ("CS-TV","selected") && 0<limit<=48 && 1e-7<=tolerance<=0.01 &&
            0<=minimum<=1 && 1<=steps<=10000 && 2<=iterations<=20 &&
            1<=cgit<=20 && 1<=innerit<=50 && 0<Float32(weight)<=1 || error("Invalid alignment")
        (;guide,limit,tolerance,minimum,steps,iterations,cg=cgit,inner=innerit,weight)
    end
    method in ("RSS","CG-SENSE","CS-TV") || error("Invalid method")
    percentile,weight=parse.(Float64,(p,w))
    iterations,cg,inner=parse.(Int,(it,cg,inner))
    0<percentile<=100 && 1<=iterations<=50 && 0<=weight<=1 &&
        1<=cg<=20 && 1<=inner<=50 || error("Invalid controls")
    method=="CS-TV" && !(2<=iterations<=20 && Float32(weight)>0) && error("Invalid TV controls")
    rows=NamedTuple[]
    # Unprefixed requests and older projects describe verified echo trains.
    joint=nothing
    if startswith(spec,"joint/")
        header,spec=split(spec,'|';limit=2)
        tokens=split(header,'/')
        length(tokens)==5 && tokens[5]=="same-region" && method=="CG-SENSE" || error("Confirm matching geometry")
        beta,tol=parse.(Float64,tokens[2:3])
        0<=beta<=1 && 1e-8<=tol<=0.1 && (beta>=1e-8 || (beta==0 && tokens[4]!="full")) || error("Invalid coupling")
        joint=(;beta,tol,model=String(tokens[4]))
    end
    shared=!startswith(spec,"independent|")
    shared || (spec=chopprefix(spec,"independent|"))
    for item in split(spec,',')
        parts=split(item,'/')
        length(parts)==(shared ? 4 : 2) || error("Invalid row")
        number,measurement=parse.(Int,parts[1:2])
        measurement>0 || error("Invalid measurement")
        if !shared
            push!(rows,(;number,measurement,te=nothing))
            continue
        end
        value=parse(Float64,parts[3])
        unit=parts[4]
        unit in ("us","ms","s") || error("Invalid units")
        te=unit=="us" ? value/1000 : unit=="ms" ? value : value*1000
        measurement>0 && 0<te<=1e6 && (isempty(rows) || te>last(rows).te) || error("Invalid order")
        push!(rows,(;number,measurement,te))
    end
    2<=length(rows)<=100 && allunique([(x.number,x.measurement) for x in rows]) || error("Invalid rows")
    if !isnothing(joint)
        shared && all(>=(1e-6),diff(getproperty.(rows,:te))) || error("Check echo spacing")
        temporal_spec(joint.model,length(rows))
    end
    cfg=(;method=String(method),percentile,iterations,weight,cg,inner,formats,registration,shared,joint)
    if !isnothing(policy)
        shared && isnothing(registration) && (policy.coils!="csv" || method!="RSS") || error("Check map compatibility")
        cfg=(;cfg...,mapSpec=String(mapSpec))
    end
    cfg,rows
end

function echo_inputs(w,rows)
    map(rows) do r
        entry=only(x.entry for x in w.rows if x.number==r.number && x.kind=="Siemens")
        record=get(w.series.records,(entry.id,r.measurement),nothing)
        binding=if !isnothing(record) && record.status=="Validated"
            record.binding
        elseif !isnothing(w.series.shared)
            w.series.shared.binding
        else
            error("Missing trajectory")
        end
        (;entry.path,signature=string(entry.stamp),file=r.number,r.measurement,r.te,
            trajectory=trajectory_payload(binding))
    end
end

function start_echoes!(s,fields)
    w=s.workspace
    config,rows=try
        echo_config(fields,w.formats)
    catch
        w.series.job=(;state="order")
        return
    end
    inputs=try
        echo_inputs(w,rows)
    catch
        w.series.job=(;state="binding")
        return
    end
    if !isnothing(w.dicom)
        # The reviewed plane must belong to this batch, even with shared trajectories.
        included=w.spatial_source==:dat && s.dat.state==:ready && any(rows) do r
            r.measurement==s.dat.summary["detail"]["number"] &&
                any(x->x.number==r.number && x.entry.id==s.dat.selected,w.rows)
        end
        if !included
            w.series.job=(;state="geometry")
            return
        end
    end
    config=(;config...,dicom=w.dicom)
    w.dicom=nothing
    w.state=:busy
    w.series.job=(;state="running",index=0,total=length(rows),device="Checking device")
    revision=w.revision
    w.task=@async run_echoes(s,revision,config,inputs)
end

function run_echoes(s,revision,config,inputs)
    w=s.workspace
    root=dirname(first(inputs).path)
    saving=config.formats!="000" || !isnothing(config.dicom)
    active()=!s.stopping && w.revision==revision && w.state==:busy
    index=0
    job=(;state="failed")
    meter=begin_compute!(s,"Echo series",0)
    try
        meter.allowed || return
        s.compute.mode=="auto" && s.gpu.state==:checking && wait(s.gpu.task)
        cuda=prefer_cuda(s)
        for gpu in (cuda ? (true,false) : (false,))
            device=gpu ? "CUDA GPU" : cuda ? "CPU fallback" : "CPU"
            try
                job=mktempdir(saving ? root : tempdir();prefix=".mrireco-") do stage
                    cmd=compute_command(s,joinpath(@__DIR__,"echo_worker.jl"),[gpu ? "cuda" : "cpu"],meter)
                    proc=lock(s.lock) do
                        active() || error("Cancelled")
                        w.series.job=(;state="running",index=0,total=length(inputs),device)
                        w.process=open(pipeline(cmd;stderr=devnull),"r+")
                    end
                    result=nothing
                    try
                        println(proc,JSON.json((;stage,inputs,config,device)))
                        flush(proc)
                        for line in eachline(proc)
                            if startswith(line,"estimate ")
                                estimate,limit=parse.(Int,split(line[10:end]))
                                lock(s.lock) do
                                    q=s.compute
                                    q.serial==meter.serial && (q.last=(;q.last...,estimate,limit))
                                end
                            elseif startswith(line,"echo ")
                                index=parse(Int,line[6:end])
                                lock(s.lock) do
                                    active() || error("Cancelled")
                                    w.series.job=(;state="running",index,total=length(inputs),device)
                                end
                            elseif line in ("invalid","mismatch","unreliable","geometry","budget","maps")
                                return (;state=line,index)
                            elseif startswith(line,"result ")
                                result=JSON.parse(line[8:end])
                            end
                        end
                        success(proc) && !isnothing(result) || error("Series worker failed")
                    finally
                        close(proc)
                    end
                    lock(s.lock) do
                        active() || error("Cancelled")
                        label=""
                        if saving
                            realpath(root)==root || error("Output root changed")
                            label=(config.shared ? "MRIRecoUI-TE-" : "MRIRecoUI-Batch-")*secret()[1:10]
                            mv(stage,joinpath(root,label))
                            isnothing(config.dicom) || remember_dicom!(w,root,label,config.method)
                        end
                        (;state="ready",result,label,frame=1)
                    end
                end
                break
            catch
                gpu && lock(active,s.lock) || rethrow()
            end
        end
    catch
        job=(;state="failed",index)
    finally
        lock(s.lock) do
            ready=job.state=="ready"
            finish_compute!(s,meter,active() ? job.state : "cancelled",ready ? job.result["device"] : "";
                peak=ready ? get(job.result,"peakRSS",0) : 0)
            if active()
                w.process=nothing
                w.state=:ready
                w.series.job=job
                job.state=="ready" && capture_echoes!(s,inputs,config,job.result)
                w.revision+=1
            end
        end
    end
end
