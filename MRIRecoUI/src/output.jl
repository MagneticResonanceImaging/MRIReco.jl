# A unique directory belongs to one completed reconstruction. No source names
# enter output paths. All leaf files are published together by a directory rename.
function remember_dicom!(w,root,label,method)
    folder=joinpath(root,label,method)
    zip=joinpath(folder,"dicom.zip")
    path=isfile(zip) ? zip : joinpath(folder,"dicom","image-0001.dcm")
    sig=checked_stamp(dirname(path),path)
    isnothing(sig) && return
    push!(w.downloads,(;path,sig,label,method,kind=isfile(zip) ? "zip" : "dcm"))
    length(w.downloads)>3 && popfirst!(w.downloads)
end

include("volume_output.jl")

function queue_output!(s,result;iterative=nothing)
    d,w = s.demo,s.workspace
    if isnothing(result)
        w.project.draft=nothing
        return
    end
    if !isnothing(d.file) && d.file.depth>1
        return queue_volume!(s,iterative)
    end
    capture_project!(s,result,iterative)
    f = d.file
    (isnothing(f) || f.example || (w.formats=="000" && isnothing(w.dicom))) && return
    m = get(f,:dat,false) ? s.dat : s.mrd
    index = findfirst(e->e.id==m.selected,m.entries)
    isnothing(index) && return
    entry = m.entries[index]
    derived = m.root==w.stage
    root = derived ? s.dat.root : m.root
    isnothing(root) && return
    adapter = derived ? w.adapter : nothing
    seq = derived ? findfirst(r->r.number==adapter.number,w.rows) : findfirst(r->r.entry.path==entry.path,w.rows)
    method = isnothing(iterative) ? (f.channels==1 ? "Direct" : "RSS") :
        iterative.settings.method=="raw" ? "Corrected-RSS" :
        iterative_label(iterative.settings)
    depth = isnothing(iterative) ? f.depth : 1
    device = isnothing(iterative) ? ("fallback" in d.events ? "CPU fallback" : "cuda" in d.events ? "CUDA GPU" : "CPU") : iterative.device
    dicom=w.dicom
    w.dicom=nothing
    meta = (;method,device,depth,dicom,sequence=seq,adapter,acquisition=f,versions=result.versions,julia=string(VERSION),
             settings=isnothing(iterative) ? nothing : iterative.settings,
             statistics=isnothing(iterative) ? nothing : iterative.stats)
    formats = w.formats
    # Private worker input. Never merge source paths into the saved metadata.
    binding = if formats[1]=='1' && get(f,:dat,false) && get(f,:radial,false)
        (;entry.path,signature=string(entry.stamp),f.measurement,trajectory=trajectory_payload(m.trajectory_stamp))
    end
    label = "MRIRecoUI-"*string(d.id)*"-"*secret()[1:10]
    dest = joinpath(root,label)
    item = (;label,method,state="saving",formats)
    push!(w.saves,item)
    length(w.saves)>30 && popfirst!(w.saves)
    filter!(!istaskdone,w.writers)
    reader=w.reader
    task = @async begin
        state = "failed"
        try
            isdir(root) && realpath(root)==root || error("Output root changed")
            mktempdir(root;prefix=".mrireco-") do stage
                worker = joinpath(@__DIR__,"output_worker.jl")
                cmd = addenv(worker_command(worker),"MRIUI_SIEMENS_READER"=>reader)
                open(pipeline(cmd;stderr=devnull),"w") do io
                    println(io,JSON.json((;stage,formats,meta,binding,dims=size(result.volume))))
                    write(io,result.volume)
                end
                isfile(joinpath(stage,method,"settings.json")) || error("Incomplete output")
                realpath(root)==root && !ispath(dest) || error("Output changed")
                mv(stage,dest)
                state = "saved"
            end
        catch
            # A failed export must not trigger a second scientific reconstruction.
        finally
            lock(s.lock) do
                state=="saved" && !isnothing(dicom) && remember_dicom!(w,root,label,method)
                i = findfirst(x->x.label==label,w.saves)
                isnothing(i) || (w.saves[i]=(;item...,state))
            end
        end
    end
    push!(w.writers,task)
end
