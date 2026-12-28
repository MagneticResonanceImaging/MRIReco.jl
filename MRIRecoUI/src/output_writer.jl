module OutputWriter
import JLD2, CodecZlib, JSON
using ..DerivedDICOM

function png_chunk(io,name,data)
    bytes = vcat(collect(codeunits(name)),data)
    crc = ccall((:crc32,CodecZlib.libz),Culong,(Culong,Ptr{UInt8},Cuint),0,bytes,length(bytes))
    write(io,hton(UInt32(length(data))),bytes,hton(UInt32(crc)))
end

function png(path,a,lo,hi)
    nx,ny = size(a)
    rows = zeros(UInt8,nx+1,ny)
    if hi>lo
        rows[2:end,:] .= round.(UInt8,255 .* clamp.((a .- lo)./(hi-lo),0,1))
    end
    open(path,"w") do io
        write(io,UInt8[137,80,78,71,13,10,26,10])
        header = IOBuffer()
        write(header,hton(UInt32(nx)),hton(UInt32(ny)),UInt8[8,0,0,0,0])
        png_chunk(io,"IHDR",take!(header))
        png_chunk(io,"IDAT",transcode(CodecZlib.ZlibCompressor,vec(rows)))
        png_chunk(io,"IEND",UInt8[])
    end
end

function npy(path,a)
    type = eltype(a)==Float32 ? "<f4" : eltype(a)==UInt16 ? "<u2" : "<c8"
    header = "{'descr': '$type', 'fortran_order': True, 'shape': $(size(a)), }"
    header *= " "^mod(-11-length(header),64)*"\n"
    open(path,"w") do io
        write(io,0x93,"NUMPY",0x01,0x00,htol(UInt16(length(header))),header,Array(a))
    end
end

function store(stage,formats,meta,v)
    all(isfinite,v) || error("Nonfinite signal")
    method = meta["method"]
    folder = mkdir(joinpath(stage,method))
    z = meta["depth"]
    rss = method in ("RSS","Corrected-RSS")
    image = v[:,:,1:z]
    magnitude = abs.(image)
    peak = maximum(magnitude)
    coils = method=="RSS" ? reshape(@view(v[:,:,z+1:end]),size(v,1),size(v,2),z,:) : nothing
    meta["axes"] = ["x","y","slice"]
    meta["preview_peak"] = peak
    meta["formats"] = [name for (i,name) in enumerate(("JLD2","PNG","NumPy")) if formats[i]=='1']
    if !isnothing(get(meta,"dicom",nothing))
        acq=meta["acquisition"]
        series=get(acq,"series",nothing)
        times=if !isnothing(series) && series["axis"]=="TE"
            [series["value"]*Dict("ms"=>1.0,"us"=>0.001,"s"=>1000.0)[series["unit"]]]
        end
        info=DerivedDICOM.export_series(folder,collect(eachslice(magnitude;dims=3)),meta["dicom"],method;
            times,peak,fov=get(acq,"fov",nothing))
        meta["dicom_export"]=info
        push!(meta["formats"],"DICOM")
    end
    if formats[1]=='1'
        dir = mkdir(joinpath(folder,"julia"))
        JLD2.jldopen(joinpath(dir,"reconstruction.jld2"),"w") do file
            file["settings_json"] = JSON.json(meta)
            file["axes"] = ["x","y","slice"]
            file["magnitude"] = magnitude
            rss || (file["image"] = image)
            if !isnothing(coils)
                file["coil_axes"] = ["x","y","slice","channel"]
                file["coil_images"] = Array(coils)
            end
        end
    end
    for kind in (rss ? ("magnitude",) : ("magnitude","phase","real","imaginary","complex"))
        formats[3]=='0' && (formats[2]=='0' || kind in ("imaginary","complex")) && continue
        a = kind=="magnitude" ? magnitude : kind=="phase" ? angle.(image) :
            kind=="real" ? real.(image) : kind=="imaginary" ? imag.(image) : image
        if formats[2]=='1' && kind in ("magnitude","phase","real")
            dir = mkpath(joinpath(folder,"png",kind))
            lo,hi = kind=="phase" ? (-pi,pi) : kind=="real" ? (-peak,peak) : (0,peak)
            for k in 1:z
                png(joinpath(dir,"slice-"*lpad(k,4,'0')*".png"),view(a,:,:,k),lo,hi)
            end
        end
        if formats[3]=='1'
            dir = mkpath(joinpath(folder,"numpy",kind))
            npy(joinpath(dir,"image.npy"),a)
        end
    end
    if formats[3]=='1' && !isnothing(coils)
        dir = mkpath(joinpath(folder,"numpy","complex"))
        npy(joinpath(dir,"coil_images.npy"),coils)
    end
    write(joinpath(folder,"settings.json"),JSON.json(meta))
end

function export_coordinates(dir,binding,R)
    path = binding["path"]
    check(st) = string(st)==binding["signature"] || error("Acquisition changed")
    check(R.checked_stamp(dirname(path),path))
    a = open(path,"r") do io
        check(R.stamp(stat(io)))
        d = R.inspect(io,binding["measurement"];source=R.decoder(path)).detail
        result = R.bound_trajectory(io,path,d,binding["trajectory"])
        check(R.stamp(stat(io)))
        result
    end
    check(R.checked_stamp(dirname(path),path))
    file = joinpath(dir,"trajectory.jld2")
    JLD2.jldopen(file,"w") do f
        f["nodes"] = a.nodes
        isnothing(get(a,:adc,nothing)) || (f["t_adc"] = a.adc)
    end
    arrays,t,_ = R.numeric_members(read(file),".jld2",String[])
    isequal(only(arrays),a.nodes) && isequal(t,get(a,:adc,nothing)) || error("Invalid trajectory readback")
end

include("volume_writer.jl")

function main(exporter)
    r = JSON.parse(readline(stdin))
    v = read!(stdin,Array{ComplexF32}(undef,r["dims"]...))
    meta = r["meta"]
    if haskey(r,"recipe")
        maps=isnothing(r["maps"]) ? nothing : read!(stdin,Array{ComplexF32}(undef,r["maps"]...))
        return store_volume(r["stage"],r["formats"],meta,v,maps,r["recipe"])
    end
    store(r["stage"],r["formats"],meta,v)
    if !isnothing(get(r,"binding",nothing))
        exporter(joinpath(r["stage"],meta["method"],"julia"),r["binding"])
    end
end
end
