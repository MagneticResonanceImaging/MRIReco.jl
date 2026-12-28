"""Bounded format hints. A positive signature still requires structural validation."""
module InputProbe
const PREFIX = 65544
const NUMERIC = (".npy",".npz",".mat",".jld2",".csv")
const HDF = UInt8[0x89,0x48,0x44,0x46,13,10,26,10]
const NPY = UInt8[0x93,0x4e,0x55,0x4d,0x50,0x59]
const ZIP = UInt8[0x50,0x4b,3,4]
const HDF_OFFSETS = (0,512,1024,2048,4096,8192,16384,32768,65536)

matches(b,offset,magic) = length(b)>=offset+length(magic) && view(b,offset+1:offset+length(magic))==magic

function raid(b,total)
    length(b)>=8 || return false
    io=IOBuffer(b)
    ltoh(read(io,UInt32))==0 || return false
    n=Int(ltoh(read(io,UInt32)))
    1<=n<=64 && 8+152n<=length(b) || return false
    ranges=Tuple{UInt64,UInt64}[]
    for i in 0:n-1
        seek(io,16+152i)
        start=ltoh(read(io,UInt64))
        size=ltoh(read(io,UInt64))
        8+152n<=start<=total && 4<=size<=UInt64(total)-start || return false
        push!(ranges,(start,start+size))
    end
    sort!(ranges)
    all(ranges[i][2]<=ranges[i+1][1] for i in 1:n-1)
end

function header(b)
    n=findfirst(==(0x0a),view(b,1:min(length(b),1024)))
    isnothing(n) && return ""
    line=String(b[1:n-1])
    isvalid(line) || return ""
    lowercase(strip(replace(line,'\ufeff'=>"")))
end

function signature(b,total=length(b))
    matches(b,0,NPY) && return ".npy"
    matches(b,0,ZIP) && return ".npz"
    any(i->matches(b,i,HDF),HDF_OFFSETS) && return ".jld2"
    matches(b,124,UInt8[0,1,73,77]) && return ".mat"
    raid(b,total) && return ".dat"
    line=header(b)
    startswith(line,"source,units,") && return ".csv"
    cols=strip.(split(line,r"[,;\t ]+"))
    (all(in(cols),("sample","profile","channel","real","imag")) ||
     all(in(cols),("kx","ky"))) && return ".csv"
    ""
end

function detect(path)
    open(path,"r") do io
        signature(read(io,PREFIX),filesize(io))
    end
end

# The persisted tag describes the decoder, never an arbitrary user filename.
function tag(path,role)
    role=="field" && return ".csv"
    fmt=detect(path)
    isempty(fmt) && return lowercase(splitext(path)[2])
    fmt
end

function table(bytes)
    first=header(bytes)
    startswith(first,"source,units,") && return bytes
    occursin(',',first) && !matches(bytes,0,UInt8[0xef,0xbb,0xbf]) && return bytes
    # Only unquoted, rectangular numeric tables are accepted.
    sep=occursin('\t',first) ? '\t' : occursin(';',first) ? ';' : occursin(',',first) ? ',' : ' '
    out=IOBuffer()
    for line in eachline(IOBuffer(bytes))
        sizeof(line)<=4096 || error("Table row too long")
        if position(out)==0
            line=first
        end
        println(out,sep==' ' ? join(split(line),',') : replace(line,sep=>','))
    end
    take!(out)
end

function numeric(bytes)
    ext=signature(bytes)
    ext in NUMERIC || error("Unsupported numeric format")
    (ext==".csv" ? table(bytes) : bytes),ext
end
end
