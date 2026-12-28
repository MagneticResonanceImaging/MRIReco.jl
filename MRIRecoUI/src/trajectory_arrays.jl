# Numeric data only. No pickle, Julia object deserialization or archive extraction.
import ZipArchives as Z
import HDF5
const TRAJ_LIMIT = 128 * 1024^2
validtraj(ok, why=:arrayformat) = ok || throw(Rejected(why))

function npy_header(io,total;signal=false)
    validtraj(read(io,6)==UInt8[0x93,0x4e,0x55,0x4d,0x50,0x59])
    version = read(io,UInt8)
    validtraj(version in 1:3 && read(io,UInt8)==0)
    n = Int(version==1 ? ltoh(read(io,UInt16)) : ltoh(read(io,UInt32)))
    validtraj(0<n<=4096)
    header = String(read(io,n))
    validtraj(isvalid(header) && endswith(header,"\n"))
    dtype = match(r"""['"]descr['"]\s*:\s*['"]([<>=])([fc])(16|[48])['"]""",header)
    order = match(r"""['"]fortran_order['"]\s*:\s*(True|False)""",header)
    shape = match(r"""['"]shape['"]\s*:\s*\(([\d, ]+)\)""",header)
    validtraj(!isnothing(dtype) && !isnothing(order) && !isnothing(shape))
    dims = Tuple(parse.(Int,strip.(filter(x->!isempty(strip(x)),split(shape[1],',')))))
    T = get(Dict("f4"=>Float32,"f8"=>Float64,"c8"=>ComplexF32,"c16"=>ComplexF64),dtype[2]*dtype[3],nothing)
    validtraj(!isnothing(T) && (signal ? T<:Complex : T<:Real))
    validtraj(1<=length(dims)<=4 && all(d->0<d<=8_000_000,dims) &&
        prod(big.(dims))<=8_000_000 && prod(dims)*sizeof(T)==total-position(io),:capacity)
    (;dims,T,endian=dtype[1],fortran=order[1]=="True")
end

function numeric_npy(bytes;signal=false)
    io = IOBuffer(bytes)
    (;dims,T,endian,fortran) = npy_header(io,length(bytes);signal)
    data = read!(io,Vector{T}(undef,prod(dims)))
    if endian!="=" && (endian=="<") != (Base.ENDIAN_BOM==0x04030201)
        parts=reinterpret(real(T),data)
        parts .= bswap.(parts)
    end
    fortran || length(dims)==1 ? reshape(data,dims) :
        permutedims(reshape(data,reverse(dims)),reverse(1:length(dims)))
end

function selected_keys(names,fields)
    fields = map(fields) do field
        startswith(field,"#") || return field
        i = tryparse(Int,field[2:end])
        validtraj(!isnothing(i) && i in eachindex(names),:keys)
        names[i]
    end
    groups = [["ktraj_adc_x","ktraj_adc_y"],["kx","ky"],["x","y"],["ktraj_adc"],
              ["ktraj"],["trajectory"],["nodes"],["kspace"]]
    if isempty(fields)
        # Pulseq also exports the full gradient raster. Only ADC nodes match signal.
        candidates = filter(g->all(in(names),g),groups)
        if !isempty(candidates) && first(candidates)==first(groups)
            candidates = [first(groups)]
        end
        if isempty(candidates) && length(names)==1
            candidates = [collect(names)]
        end
        validtraj(length(candidates)==1,:keys)
        fields = only(candidates)
    end
    validtraj(1<=length(fields)<=2 && allunique(fields) && all(in(names),fields),:keys)
    validtraj(all(x->occursin(r"^[a-zA-Z0-9_]{1,48}$",x),fields),:keys)
    timing = "t_adc" in names ? "t_adc" : "t" in names ? "t" : nothing
    fields,timing
end

function checked_archive(bytes)
    archive=Z.ZipReader(bytes)
    validtraj(1<=Z.zip_nentries(archive)<=64,:capacity)
    files=Z.zip_names(archive)
    validtraj(allunique(files) && all(x->occursin(r"^[a-zA-Z0-9_]{1,80}\.npy$",x),files))
    total=0
    for i in eachindex(files)
        size=Z.zip_uncompressed_size(archive,i)
        compressed=Z.zip_compressed_size(archive,i)
        validtraj(0<size<=TRAJ_LIMIT && 0<compressed<=length(bytes) && size<=512compressed,:capacity)
        total+=Int(size)
        validtraj(total<=2TRAJ_LIMIT,:capacity)
    end
    archive
end

function numeric_members(bytes,ext,fields;selection=nothing)
    if ext==".npy"
        return [numeric_npy(bytes)],nothing,["array"]
    elseif ext==".npz"
        archive = checked_archive(bytes)
        files = Z.zip_names(archive)
        names = chop.(files;tail=4)
        keys,time = selected_keys(names,fields)
        isnothing(selection) || append!(selection,indexin(keys,names))
        function loadmember(key)
            i = findfirst(==(key*".npy"),files)
            # ZipArchives checks both the declared length and CRC.
            numeric_npy(Z.zip_readentry(archive,i))
        end
        return map(loadmember,keys),isnothing(time) ? nothing : loadmember(time),keys
    end
    if ext==".mat" && mat5(bytes)
        names,arrays=mat_numeric(bytes)
        keys,time=selected_keys(names,fields)
        indices=indexin(keys,names)
        isnothing(selection) || append!(selection,indices)
        a=[arrays[i] for i in indices]
        validtraj(all(x->eltype(x)<:Real,a))
        return a,isnothing(time) ? nothing : arrays[findfirst(==(time),names)],keys
    end
    validtraj(ext in (".jld2",".mat"))
    HDF5.h5open(bytes,"r") do file
        A = HDF5.API
        names = filter(!=("_types"),Base.keys(file))
        validtraj(1<=length(names)<=64,:capacity)
        keys,time = selected_keys(names,fields)
        isnothing(selection) || append!(selection,indexin(keys,names))
        load_numeric(name) = numeric_dataset(file,name)
        map(load_numeric,keys),isnothing(time) ? nothing : load_numeric(time),keys
    end
end

# A storage-order conversion must finish before assigning physical axes.
function canonical_axes(arrays,ns,np,layout)
    pair = length(arrays)==2
    validtraj(all(a->size(a)==size(first(arrays)),arrays),:nodecount)
    a = first(arrays)
    validtraj(length(a)==ns*np*(pair ? 1 : 2),:nodecount)
    dims = Tuple(filter(!=(1),size(a)))
    a = pair ? cat((reshape(x,1,dims...) for x in arrays)...;dims=1) : reshape(a,dims)
    labels = Dict('d'=>2,'s'=>ns,'p'=>np,'n'=>ns*np)
    layouts = ["dsp","dps","sdp","pds","spd","psd","dn","nd"]
    choices = filter(x->(!pair || startswith(x,"d")) && Tuple(labels[k] for k in x)==size(a),layouts)
    if layout in ("auto","sample","profile")
        validtraj(length(choices)==1,:axes)
        chosen = only(choices)
    else
        chosen = first(split(layout,'-'))
        validtraj(chosen in choices,:axes)
    end
    if occursin('n',chosen)
        fast = last(split(layout,'-'))
        validtraj(fast in ("sample","profile"),:axes)
        v = chosen=="dn" ? a : permutedims(a)
        nodes = fast=="sample" ? reshape(v,2,ns,np) : permutedims(reshape(v,2,np,ns),(1,3,2))
        return nodes,chosen*"-"*fast
    end
    permutedims(a,Tuple(findfirst(==(c),chosen) for c in "dsp")),chosen
end

function csv_arrays(bytes,ns,np)
    io = IOBuffer(bytes)
    header = strip.(split(lowercase(strip(readline(io))),','))
    indexed = length(header)==4
    validtraj(sort(header)==(indexed ? ["kx","ky","profile","sample"] : ["kx","ky"]))
    idx(k) = findfirst(==(k),header)
    ix,iy,ip,is = idx.(("kx","ky","profile","sample"))
    a = Array{Float64}(undef,2,ns*np)
    for j in 1:ns*np
        row = csvrow(io,length(header))
        if indexed
            validtraj(tryparse(Int,row[ip])==cld(j,ns) && tryparse(Int,row[is])==mod1(j,ns),:ordering)
        end
        a[1,j],a[2,j] = scalar(row[ix]),scalar(row[iy])
    end
    validtraj(eof(io),:nodecount)
    [a],nothing,["kx","ky"],indexed
end

function import_nodes(bytes,ext,d,opts;spiral=false)
    ns,np = d.samples,d.profiles
    validtraj(length(opts)==11 && opts[end]=="confirmed",:axes)
    selection = Int[]
    source,unit,layout,order,nx_,ny_,fx_,fy_,fz_,keytext,_ = opts
    validtraj(source in ("nominal","measured","explicit") && occursin(r"^(xy|yx)([+-]{2})?$",order))
    signs = length(order)==2 ? "++" : order[3:4]
    order = order[1:2]
    nx,ny = parse(Int,nx_),parse(Int,ny_)
    fx,fy,fz = scalar.((fx_,fy_,fz_))
    validtraj(all(n->8<=n<=1024 && iseven(n),(nx,ny)) && all(x->0<x<=10000,(fx,fy,fz)),:scale)
    if ext==".csv"
        arrays,time,keys,indexed = csv_arrays(bytes,ns,np)
        indexed && (layout="sample")
    else
        fields = isempty(keytext) ? String[] : String.(split(keytext,','))
        arrays,time,keys = numeric_members(bytes,ext,fields;selection)
        ext==".npy" && push!(selection,1)
    end
    coords,chosen = canonical_axes(arrays,ns,np,layout)
    if !isnothing(time)
        validtraj(length(time)==ns*np && count(!=(1),size(time))==1 && all(isfinite,time),:timing)
        tt = vec(time)
        for i in 2:length(tt)
            dt = (Float64(tt[i])-tt[i-1])*1e6
            validtraj(dt>0 && (mod(i-1,ns)==0 || isapprox(dt,d.dwell;rtol=1e-5,atol=1e-5)),:timing)
        end
    end
    validtraj(unit in ("cycles/m","cycles/pixel","rad/m","rad/pixel","grid"),:scale)
    nodes = Array{Float32}(undef,2,ns,np)
    factors = Float64[]
    for axis in 1:2
        n = (nx,ny)[axis]
        scale = endswith(unit,"/m") ? (fx,fy)[axis]/(1000n) : unit=="grid" ? 1/n : 1.0
        startswith(unit,"rad/") && (scale /= 2pi)
        signs[axis]=='-' && (scale = -scale)
        push!(factors,scale)
        src = order=="xy" ? axis : 3-axis
        for p in 1:np, i in 1:ns
            nodes[axis,i,p] = Float64(coords[src,i,p])*scale
        end
    end
    report = sampling_report(nodes,d.dwell,String(source))
    checked = radial_report(report,(nx,ny,1),d.channels;spiral)
    validtraj(isnothing(checked.radialBlock),:geometry)
    known = SAFE_KEYS
    mapping = all(k->k in known,keys) ? join(keys,", ") : "Custom numeric datasets"
    warnings = String[]
    source=="nominal" && push!(warnings,"Nominal coordinates do not measure gradient delays.")
    isnothing(time) && push!(warnings,"Using acquisition dwell without an ADC vector.")
    provenance = (;selection,factors,excludedSamples=0,warnings,outputUnits="cycles/pixel",
                  timingSource=isnothing(time) ? "acquisition dwell" : "ADC seconds",format=ext,layout=chosen,order,polarity=signs,units=unit,shape=size(first(arrays)),mapping,
                  timing=!isnothing(time),grid=(nx,ny),fov=(fx,fy,fz))
    plan = (;d.conversion...,block=nothing,grid=(nx,ny,1),fov=(fx,fy,fz),inferred=String[],missing_fields=String[])
    (;nodes,adc=isnothing(time) ? nothing : Float64.(vec(time)),detail=(;d...,conversion=plan,trajectory=(;checked...,units=unit,provenance)))
end

function numeric_dataset(file,name;metadata=false,signal=false)
    A=HDF5.API
    hard = Ref(false)
    A.h5l_iterate(file,A.H5_INDEX_NAME,A.H5_ITER_INC) do _, key, info
        unsafe_string(key)==name || return 0
        hard[] = unsafe_load(info).linktype == A.H5L_TYPE_HARD
        1
    end
    validtraj(hard[])
    d = file[name]
    validtraj(d isa HDF5.Dataset && 1<=ndims(d)<=4 &&
        0<prod(big.(size(d)))<=8_000_000,:capacity)
    p = HDF5.get_create_properties(d)
    try
        validtraj(A.h5p_get_layout(p) in (A.H5D_CHUNKED,A.H5D_COMPACT,A.H5D_CONTIGUOUS) &&
            A.h5p_get_external_count(p)==0 && A.h5p_get_nfilters(p)==0)
        if signal
            dt=HDF5.datatype(d)
            validtraj(A.h5t_get_class(dt)==A.H5T_COMPOUND && A.h5t_get_nmembers(dt)==2 &&
                      A.h5t_get_size(dt) in (8,16))
            T=eltype(d)
            validtraj(T in (ComplexF32,ComplexF64,NamedTuple{(:re,:im),Tuple{Float32,Float32}},
                            NamedTuple{(:re,:im),Tuple{Float64,Float64}},
                            NamedTuple{(:real,:imag),Tuple{Float32,Float32}},NamedTuple{(:real,:imag),Tuple{Float64,Float64}}))
            metadata && return (size(d),sizeof(T)==8 ? ComplexF32 : ComplexF64)
            a=read(d)
            return T<:Complex ? a : map(x->complex(x[1],x[2]),a)
        end
        validtraj(A.h5t_get_class(HDF5.datatype(d))==A.H5T_FLOAT && eltype(d) in (Float32,Float64))
        metadata ? (size(d),eltype(d)) : read(d)
    finally
        close(p)
    end
end
