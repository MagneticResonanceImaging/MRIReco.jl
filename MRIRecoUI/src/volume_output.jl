# Private output is staged beside the signal. Only the writer sees local paths.
function queue_volume!(s,advanced)
    d,w=s.demo,s.workspace
    f=d.file
    x=isnothing(advanced) ? nothing : s.sense.settings
    device=isnothing(advanced) ? ("fallback" in d.events ? "CPU fallback" : "cuda" in d.events ? "CUDA GPU" : "CPU") : advanced.device
    replay=w.project.state==:replaying
    replay || (w.project.draft=nothing)
    draft=try
        volume_draft(s,x,device;route=isnothing(advanced) ? "Direct" : advanced.stats["route"])
    catch
        nothing
    end
    replay || (w.project.draft=draft)
    f.example && return
    dicom=w.dicom
    w.dicom=nothing
    formats=w.formats
    copy_mrd=w.keep_mrd && !replay && !get(f,:siemens3d,false)
    w.keep_mrd=false
    input=copy_mrd ? get(filter(e->e.id==s.mrd.selected,s.mrd.entries),1,nothing) : nothing
    formats=="000" && isnothing(dicom) && !copy_mrd && return
    method=volume_method(f,x)
    label="MRIRecoUI-"*string(d.id)*"-"*secret()[1:10]
    item=(;label,method,state="saving",formats)
    push!(w.saves,item)
    length(w.saves)>30 && popfirst!(w.saves)
    filter!(!istaskdone,w.writers)
    data=isnothing(advanced) ? d.result.volume : advanced.image
    maps=isnothing(advanced) ? nothing : advanced.maps
    stats=isnothing(advanced) ? nothing : advanced.stats
    task=@async begin
        state="failed"
        root=nothing
        try
            root=dirname(first(draft.slots).path)
            dest=joinpath(root,label)
            isdir(root) && realpath(root)==root || error("Output root changed")
            recipe=freeze_project(draft)
            meta=(;method,device,depth=f.depth,dicom,statistics=stats,acquisition=f,private_mrd=copy_mrd)
            mktempdir(root;prefix=".mrireco-") do stage
                cmd=worker_command(joinpath(@__DIR__,"output_worker.jl"))
                open(pipeline(cmd;stderr=devnull),"w") do io
                    println(io,JSON.json((;stage,formats,meta,recipe,dims=size(data),maps=isnothing(maps) ? nothing : size(maps))))
                    write(io,data)
                    isnothing(maps) || write(io,maps)
                end
                isfile(joinpath(stage,method,"settings.json")) || error("Incomplete output")
                folder=joinpath(stage,method,"recipe")
                document=read(joinpath(folder,"project.json"),String)
                write(joinpath(folder,"replay.jl"),project_script(document;volume=true))
                if copy_mrd
                    path=joinpath(mkdir(joinpath(stage,method,"mrd")),"acquisition.mrd")
                    bytes=read_source(dirname(input.path),input)
                    write(path,bytes)
                    project_check(project_digest(path,"signal")==bytes2hex(SHA.sha256(bytes)))
                end
                realpath(root)==root && !ispath(dest) || error("Output changed")
                mv(stage,dest)
                state="saved"
            end
        catch
            # A failed save leaves the reconstructed volume available.
        finally
            lock(s.lock) do
                state=="saved" && !isnothing(dicom) && remember_dicom!(w,root,label,method)
                i=findfirst(t->t.label==label,w.saves)
                isnothing(i) || (w.saves[i]=(;item...,state))
            end
        end
    end
    push!(w.writers,task)
end
