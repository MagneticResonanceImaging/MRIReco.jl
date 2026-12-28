# Loaded in the isolated catalog process. Return shape and type only.
module ProbeCatalog
using ..MRIRecoUI: InputProbe, AxisInference, MRDReader, SiemensReader, checked_stamp, stamp, MRD_LIMIT
const R=SiemensReader
const H=R.HDF5

function hdf_role(path)
    H.h5open(path,"r") do file
        if haskey(file,"dataset")
            group=MRDReader.local_object(file,"dataset")
            if group isa H.Group && haskey(group,"xml") && haskey(group,"data")
                MRDReader.header(MRDReader.dataset(group,"xml",1))
                MRDReader.dataset(group,"data",65536)
                return :mrd
            end
        end
        length(file)<=65 || error("Too many datasets")
        :numeric
    end
end

# Only small scalar attributes from already validated local numeric datasets.
function attribute(dataset,key)
    attrs=H.attributes(dataset)
    haskey(attrs,key) || return nothing
    a=attrs[key]
    try
        size(a)==() || return nothing
        dt=H.datatype(a)
        try
            A=H.API
            if key=="group"
                A.h5t_get_class(dt)==A.H5T_INTEGER && A.h5t_get_size(dt)<=8 || return nothing
            else
                A.h5t_get_class(dt)==A.H5T_STRING && !A.h5t_is_variable_str(dt) &&
                    A.h5t_get_size(dt)<=128 || return "?"
            end
            read(a)
        finally
            close(dt)
        end
    finally
        close(a)
    end
end

function annotate(bytes,ext,signal,nodes)
    function enrich(row,is_signal;key="",dataset=nothing)
        axes=ext==".csv" && is_signal ? (length(row.dims)==4 ? "spzc" : "spc") : ""
        units=""
        group=nothing
        if !isnothing(dataset)
            axes=something(attribute(dataset,"axes"),"")
            units=is_signal ? "" : something(attribute(dataset,"units"),"")
            group=attribute(dataset,"group")
        elseif !isempty(key)
            m=match(r"^(signal|kspace|nodes|trajectory)__(\w{2,4}?)(?:__(cycles_m|cycles_pixel|rad_m|rad_pixel|grid))?$",key)
            if !isnothing(m) && (m[1] in ("signal","kspace"))==is_signal
                axes=m[2]
                units=replace(something(m[3],""),'_'=>'/')
            end
        end
        hint=AxisInference.describe(row.dims;signal=is_signal,axes,units,group)
        (;row...,hint)
    end
    if ext==".jld2"
        return H.h5open(bytes,"r") do file
            names=filter(!=("_types"),keys(file))
            function decorate(r,s)
                d=file[names[r.index]]
                try
                    enrich(r,s;dataset=d)
                finally
                    close(d)
                end
            end
            map(r->decorate(r,true),signal),map(r->decorate(r,false),nodes)
        end
    end
    names=ext==".npz" ? chop.(R.Z.zip_names(R.checked_archive(bytes));tail=4) : String[]
    add(r,s)=enrich(r,s;key=isempty(names) ? "" : names[r.index])
    map(r->add(r,true),signal),map(r->add(r,false),nodes)
end

function inspect(path,expected)
    sig=checked_stamp(dirname(path),path)
    !isnothing(sig) && string(sig)==expected || error("Changed file")
    format=InputProbe.detect(path)
    if format==".jld2" && hdf_role(path)==:mrd
        checked_stamp(dirname(path),path)==sig || error("Changed file")
        return (;format=".mrd",signal=[],nodes=[],legacy=false)
    end
    0<sig.size<=MRD_LIMIT && format in InputProbe.NUMERIC || error("Unsupported container")
    bytes=open(path) do io
        stamp(stat(io))==sig || error("Changed file")
        read(io,MRD_LIMIT+1)
    end
    length(bytes)==sig.size && checked_stamp(dirname(path),path)==sig || error("Changed file")
    bytes,ext=InputProbe.numeric(bytes)
    ext==format || error("Changed format")
    legacy=false
    signal=nodes=NamedTuple[]
    if ext==".csv"
        header=InputProbe.header(bytes)
        legacy=startswith(header,"source,units,")
        if !legacy && occursin("real",header)
            signal=R.trajectory_catalog(bytes,ext;signal=true)
        elseif !legacy
            cols=strip.(split(header,','))
            sort(cols) in (["kx","ky"],["kx","ky","profile","sample"],["kx","ky","kz"],
                           ["kx","ky","kz","profile","sample"]) || error("Unsupported columns")
            nodes=[(;label="coordinates",index=1,dims=[length(cols)],type="table")]
        end
    elseif ext==".npy"
        h=try
            R.npy_header(IOBuffer(bytes),length(bytes);signal=true)
        catch e
            e isa R.Rejected || rethrow()
            R.npy_header(IOBuffer(bytes),length(bytes))
        end
        rows=[(;label="array",index=1,dims=h.dims,type=string(h.T))]
        h.T<:Complex ? (signal=rows) : (nodes=rows)
    else
        signal=R.trajectory_catalog(bytes,ext;signal=true)
        nodes=R.trajectory_catalog(bytes,ext)
    end
    filter!(r->length(r.dims) in 2:4,signal)
    legacy || !isempty(signal) || !isempty(nodes) || error("No supported data")
    signal,nodes=annotate(bytes,ext,signal,nodes)
    (;format,signal,nodes,legacy)
end
end
