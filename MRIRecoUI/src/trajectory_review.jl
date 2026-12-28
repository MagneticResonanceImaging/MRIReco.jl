# Only a bounded magnitude trace crosses the private inspection pipe. Never
# expose raw complex values, channel vectors or scanner identifiers.
function profile_review(io,d,nodes;source=nothing)
    index = siemens_index(io,raid_entries(seekstart(io))[d.number])
    data = readRawSiemens(io,[first(index.offsets)],(d.samples,d.channels),d.ids,d.dwell;source)
    profile_review(nodes,only(data.raw.profiles).data)
end

function profile_review(nodes,signal)
    ns = size(nodes,2)
    validtraj(ns==size(signal,1) && ns>=2,:nodecount)
    samples = unique(round.(Int,range(1,ns,length=min(ns,512))))
    k(i) = Float64.(nodes[:,i,1])
    rss = [sqrt(sum(abs2,ComplexF64.(signal[i,:]))) for i in samples]
    peak = maximum(rss)
    validtraj(isfinite(peak),:coordinates)
    # Each spacing is measured against the immediate predecessor in the
    # original acquisition, even when the trace is displayed at reduced size.
    traces = map(enumerate(samples)) do (j,i)
        x,y = k(i)
        step = i==1 ? nothing : hypot((k(i).-k(i-1))...)
        (;i,x,y,radius=hypot(x,y),step,signal=peak>0 ? rss[j]/peak : 0.0)
    end
    (;profile=1,traces)
end

const SAFE_KEYS = ("kx","ky","kz","x","y","z","ktraj_adc_x","ktraj_adc_y","ktraj_adc","ktraj",
                   "trajectory","nodes","array","t_adc","t","ktraj_x","ktraj_y")
function trajectory_catalog(bytes,ext;signal=false)
    validtraj(0<length(bytes)<=TRAJ_LIMIT,:capacity)
    function row(key,index,dims,T)
        label = key in SAFE_KEYS ? key : "Array $index"
        (;label,index,dims,type=string(T))
    end
    if ext==".npy"
        h = npy_header(IOBuffer(bytes),length(bytes);signal)
        return [row("array",1,h.dims,h.T)]
    elseif ext==".npz"
        archive = checked_archive(bytes)
        validtraj(1<=Z.zip_nentries(archive)<=64,:capacity)
        files = Z.zip_names(archive)
        validtraj(allunique(files))
        rows = NamedTuple[]
        for (i,key) in enumerate(files)
            endswith(key,".npy") || continue
            try
                h = Z.zip_openentry(archive,i) do io
                    npy_header(IOBuffer(read(io,4108)),Int(Z.zip_uncompressed_size(archive,i));signal)
                end
                push!(rows,row(chop(key;tail=4),i,h.dims,h.T))
            catch err
                err isa Rejected || rethrow()
            end
        end
        return rows
    end
    if ext==".mat" && mat5(bytes)
        names,arrays=mat_numeric(bytes)
        return [row(names[i],i,size(a),eltype(a)) for (i,a) in enumerate(arrays) if (eltype(a)<:Complex)==signal]
    elseif ext==".csv" && signal
        return [row("array",1,signal_csv(bytes;metadata=true),ComplexF32)]
    end
    validtraj(ext in (".jld2",".mat"))
    HDF5.h5open(bytes,"r") do file
        names=filter(!=("_types"),Base.keys(file))
        validtraj(1<=length(names)<=64,:capacity)
        rows=NamedTuple[]
        for (i,key) in enumerate(names)
            try
                dims,T = numeric_dataset(file,key;metadata=true,signal)
                push!(rows,row(key,i,dims,T))
            catch err
                err isa Rejected || rethrow()
            end
        end
        rows
    end
end
