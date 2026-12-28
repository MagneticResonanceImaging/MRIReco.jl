# Numeric MATLAB level 5 elements, including compressed matrices. Do not load
# structs, handles, cells or arbitrary Julia objects from a selected file.
import CodecZlib
function mat_element(io)
    tag=read(io,UInt32)
    small=Int(tag>>16)
    n=small==0 ? Int(read(io,UInt32)) : small
    kind=Int(tag & 0xffff)
    validtraj(small<=4 && n<=min(TRAJ_LIMIT,bytesavailable(io)))
    b=read(io,n)
    padding=small>0 ? 4-small : kind==15 ? 0 : mod(-n,8)
    validtraj(padding<=bytesavailable(io))
    skip(io,padding)
    kind,b
end

mat5(b)=length(b)>=128 && b[125:128]==UInt8[0,1,73,77]
function mat_numeric(bytes)
    validtraj(mat5(bytes))
    io=IOBuffer(bytes)
    seek(io,128)
    names=String[]
    arrays=Any[]
    budget=2TRAJ_LIMIT
    count=0
    while !eof(io)
        count+=1
        validtraj(count<=64,:capacity)
        kind,b=mat_element(io)
        if kind==15
            stream=CodecZlib.ZlibDecompressorStream(IOBuffer(b))
            try
                limit=min(TRAJ_LIMIT,budget,512*length(b))
                payload=read(stream,limit+1)
                validtraj(length(payload)<=limit,:capacity)
                wrapped=IOBuffer(payload)
                kind,b=mat_element(wrapped)
                validtraj(eof(wrapped))
            finally
                close(stream)
            end
        end
        budget-=length(b)
        validtraj(kind==14 && budget>=0)
        m=IOBuffer(b)
        t,flags=mat_element(m)
        validtraj(t==6 && length(flags)==8)
        cls=flags[1]
        cls in (6,7) || continue
        T=cls==7 ? Float32 : Float64
        t,d=mat_element(m)
        validtraj(t==5 && length(d) in (8,12,16))
        dims=Tuple(Int.(reinterpret(Int32,d)))
        validtraj(all(>(0),dims) && prod(big.(dims))<=8_000_000,:capacity)
        t,key=mat_element(m)
        validtraj(t==1 && length(key)<=80)
        name=String(key)
        validtraj(isvalid(name) && occursin(r"^[a-zA-Z0-9_]+$",name) && !(name in names))
        function part()
            code,raw=mat_element(m)
            validtraj(code==(T==Float32 ? 7 : 9) && length(raw)==sizeof(T)*prod(dims))
            reshape(reinterpret(T,raw),dims)
        end
        re=part()
        a=flags[2]&0x08==0 ? re : complex.(re,part())
        validtraj(eof(m))
        push!(names,name)
        push!(arrays,a)
    end
    names,arrays
end

# Indexed CSV accepts rows in any order. Indices start at one.
function signal_csv(bytes;metadata=false)
    io=IOBuffer(bytes)
    header=strip.(split(lowercase(strip(readline(io))),','))
    volume="partition" in header
    axes=volume ? ["sample","profile","partition","channel"] : ["sample","profile","channel"]
    validtraj(sort(header)==sort([axes;"real";"imag"]))
    cols=[findfirst(==(k),header) for k in [axes;"real";"imag"]]
    dims=ones(Int,length(axes))
    start=position(io)
    count=0
    while !eof(io)
        row=csvrow(io,length(cols))
        count+=1
        validtraj(count<=8_000_000,:capacity)
        for j in eachindex(dims)
            v=parse(Int,row[cols[j]])
            validtraj(1<=v<=65535)
            dims[j]=max(dims[j],v)
        end
    end
    validtraj(count==prod(big.(dims)),:nodecount)
    metadata && return Tuple(dims)
    a=fill(ComplexF32(NaN),Tuple(dims))
    seek(io,start)
    while !eof(io)
        row=csvrow(io,length(cols))
        idx=Tuple(parse(Int,row[cols[j]]) for j in eachindex(dims))
        validtraj(isnan(a[idx...]))
        a[idx...]=ComplexF32(scalar(row[cols[end-1]]),scalar(row[cols[end]]))
        validtraj(isfinite(a[idx...]))
    end
    a
end

function signal_array(bytes,ext,i)
    validtraj(1<=i<=64)
    ext==".csv" && i==1 && return signal_csv(bytes)
    ext==".npy" && i==1 && return numeric_npy(bytes;signal=true)
    if ext==".npz"
        z=checked_archive(bytes)
        validtraj(i<=Z.zip_nentries(z)<=64 && Z.zip_uncompressed_size(z,i)<=TRAJ_LIMIT &&
                  endswith(Z.zip_names(z)[i],".npy"))
        return numeric_npy(Z.zip_readentry(z,i);signal=true)
    end
    if ext==".mat" && mat5(bytes)
        a=last(mat_numeric(bytes))[i]
        validtraj(eltype(a)<:Complex)
        return a
    end
    validtraj(ext in (".mat",".jld2"))
    HDF5.h5open(bytes,"r") do file
        keys=filter(!=("_types"),Base.keys(file))
        numeric_dataset(file,keys[i];signal=true)
    end
end
