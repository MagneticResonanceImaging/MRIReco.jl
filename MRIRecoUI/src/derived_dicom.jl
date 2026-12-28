# Only derived monochrome MR magnitude, Explicit VR Little Endian.
# Construct an allowlisted dataset from scratch. No scanner metadata is copied.
module DerivedDICOM
import ZipArchives
using Random: RandomDevice
using LinearAlgebra: norm, dot, cross

const MR = "1.2.840.10008.5.1.4.1.1.4"
const EXPLICIT_LE = "1.2.840.10008.1.2.1"
uid() = "2.25."*string(rand(RandomDevice(),UInt128))

# The acquisition position is the FOV center. DICOM starts at a voxel center.
function suggest(grid,fov,pose)
    nx,ny,nz=grid
    dx,dy,dz=Float64.(collect(fov))./collect(grid)
    step=position=x=y=nothing
    if !isnothing(pose)
        x,y,z=map(k->isnothing(pose[k]) ? nothing : Float64.(collect(pose[k])),("x","y","z"))
        if nz==1 || !isnothing(z)
            position=Float64.(collect(pose["center"])) .- ((nx-1)*dx/2).*x .- ((ny-1)*dy/2).*y
            if nz>1
                step=sign(dot(cross(x,y),z))*dz
                position .-= ((nz-1)*dz/2).*z
            end
        end
    end
    (;dx,dy,thickness=dz,step,position,x,y,volume=nz>1)
end

function geometry(values)
    length(values)==15 && values[end]=="verified" || error("Confirm geometry")
    numbers=parse.(Float64,values[1:13])
    all(x->isfinite(x) && abs(x)<=1e5,numbers) || error("Invalid coordinates")
    dx,dy,thickness,step=numbers[1:4]
    minimum(numbers[1:3])>0 || error("Invalid spacing")
    position,x,y=numbers[5:7],numbers[8:10],numbers[11:13]
    abs(norm(x)-1)<1e-5 && abs(norm(y)-1)<1e-5 && abs(dot(x,y))<1e-5 ||
        error("Direction cosines must be orthonormal")
    values[14] in ("GR","SE","IR","EP","RM") || error("Unknown sequence")
    (;dx,dy,thickness,step,position,x,y,sequence=String(values[14]))
end

function decimal(v)
    isfinite(v) || error("Nonfinite DICOM decimal")
    for n in 14:-1:6
        s=string(round(Float64(v);sigdigits=n))
        length(s)<=16 && return s
    end
    error("DICOM decimal overflow")
end
multi(v)=join(decimal.(v),"\\")
function element(io,tag,vr,value)
    data=if vr=="US"
        reinterpret(UInt8,[htol(UInt16(value))])
    elseif vr=="UL"
        reinterpret(UInt8,[htol(UInt32(value))])
    elseif vr in ("OB","OW")
        value
    else
        s=string(value)
        codeunits(isodd(sizeof(s)) ? s*(vr=="UI" ? "\0" : " ") : s)
    end
    write(io,htol(UInt16(tag>>16)),htol(UInt16(tag&0xffff)),vr)
    if vr in ("OB","OW")
        write(io,UInt16(0),htol(UInt32(length(data))))
    else
        write(io,htol(UInt16(length(data))))
    end
    write(io,data)
end

function write_instance(path,fields,pixels,sop)
    meta=IOBuffer()
    element(meta,0x00020001,"OB",UInt8[0,1])
    element(meta,0x00020002,"UI",MR)
    element(meta,0x00020003,"UI",sop)
    element(meta,0x00020010,"UI",EXPLICIT_LE)
    element(meta,0x00020012,"UI","2.25.202576687592669153947213098564784963350")
    element(meta,0x00020013,"SH","MRIRecoUI_1")
    bytes=take!(meta)
    open(path,"w") do io
        write(io,zeros(UInt8,128),"DICM")
        element(io,0x00020000,"UL",length(bytes))
        write(io,bytes)
        for entry in fields
            element(io,entry...)
        end
        element(io,0x7fe00010,"OW",reinterpret(UInt8,vec(htol.(pixels))))
    end
end

# Strict readback of this writer's own staged output only.
function verify(path,fields,pixels,sop)
    open(path) do io
        seek(io,128)
        String(read(io,4))=="DICM" || error("Invalid preamble")
        previous=0
        n=0
        while !eof(io)
            tag=UInt32(ltoh(read(io,UInt16)))<<16 | ltoh(read(io,UInt16))
            tag>previous || error("Invalid tag order")
            previous=tag
            vr=String(read(io,2))
            len=Int(ltoh(read(io,UInt16)))
            if vr in ("OB","OW")
                len==0 || error("Invalid reserved bytes")
                len=Int(ltoh(read(io,UInt32)))
            end
            iseven(len) && len<=max(1024,2length(pixels)) || error("Invalid length")
            data=read(io,len)
            length(data)==len || error("Truncated output")
            if tag==0x7fe00010
                vr=="OW" && eof(io) && n==length(fields) && ltoh.(reinterpret(UInt16,data))==vec(pixels) ||
                    error("Invalid pixel readback")
                return true
            elseif tag<0x00080000
                tag==0x00020003 && rstrip(String(data),'\0')!=sop && error("UID mismatch")
                continue
            end
            n+=1
            expected,type,value=fields[n]
            tag==expected && vr==type || error("Tag mismatch")
            actual=vr=="US" ? Int(ltoh(only(reinterpret(UInt16,data)))) : rstrip(String(data),[' ','\0'])
            actual==value || error("Value mismatch")
        end
        error("Missing pixels")
    end
end

function export_series(folder,images,g,method;times=nothing,peak=maximum(x->maximum(abs,x),images),
                       fov=nothing,registered=false)
    nx,ny=size(first(images))
    independent=peak isa AbstractVector
    independent && (!isnothing(times) || length(peak)!=length(images)) && error("Invalid per-image scales")
    peaks=independent ? peak : fill(peak,length(images))
    all(p->0<p<Inf,peaks) && 0<nx<=65535 && 0<ny<=65535 || error("Invalid magnitude series")
    if !isnothing(fov)
        all(isapprox.(Float64.(collect(fov)[1:2]),[nx*g["dx"],ny*g["dy"]];rtol=1e-4)) ||
            error("Spacing disagrees with reconstruction FOV")
    end
    echoes=!isnothing(times)
    echoes && !(length(times)==length(images) && all(>(0),times) && all(>(0),diff(times))) &&
        error("Invalid TE order")

    study,series,frame=uid(),uid(),uid()
    x,y=Float64.(g["x"]),Float64.(g["y"])
    slopes=decimal.(Float64.(peaks)./65535)
    volume=!independent && !echoes && length(images)>1
    volume && iszero(g["step"]) && error("Missing slice step")
    dir=mkdir(joinpath(folder,"dicom"))
    description=get(g,"test",false) ? "TEST GEOMETRY - NOT FOR CLINICAL USE" :
        "MRIRecoUI "*method*(registered ? " aligned" : "")*" research"
    for (i,image) in enumerate(images)
        size(image)==(nx,ny) && all(isfinite,image) || error("Invalid image")
        sop=uid()
        position=Float64.(g["position"]) .+ (volume ? i-1 : 0)*g["step"].*cross(x,y)
        slope=slopes[i]
        te=echoes ? decimal(times[i]) : ""
        fields=Any[
            (0x00080008,"CS","DERIVED\\SECONDARY\\M"),
            (0x00080016,"UI",MR),(0x00080018,"UI",sop),
            (0x00080020,"DA",""),(0x00080023,"DA",""),(0x00080030,"TM",""),(0x00080033,"TM",""),
            (0x00080050,"SH",""),(0x00080060,"CS","MR"),(0x00080070,"LO","MRIRecoUI"),
            (0x00080090,"PN",""),(0x0008103e,"LO",description),
            (0x00082111,"ST","Derived magnitude. Research use only."),
            (0x00100010,"PN",""),(0x00100020,"LO",""),(0x00100030,"DA",""),(0x00100040,"CS",""),
            (0x00120062,"CS","YES"),(0x00120063,"LO","New dataset with anonymous identifiers"),
            (0x00180020,"CS",g["sequence"]),(0x00180021,"CS","NONE"),(0x00180022,"CS",""),
            (0x00180023,"CS",volume ? "3D" : "2D"),(0x00180050,"DS",decimal(g["thickness"])),
            (0x00180080,"DS",""),(0x00180081,"DS",te),(0x00180082,"DS",""),(0x00180086,"IS",string(echoes ? i : 1)),
            (0x00180091,"IS",""),(0x0020000d,"UI",study),(0x0020000e,"UI",series),
            (0x00200010,"SH",""),(0x00200011,"IS","1"),(0x00200013,"IS",string(i)),
            (0x00200032,"DS",multi(position)),(0x00200037,"DS",multi(vcat(x,y))),
            (0x00200052,"UI",frame),(0x00201040,"LO",""),
            (0x00280002,"US",1),(0x00280004,"CS","MONOCHROME2"),
            (0x00280010,"US",ny),(0x00280011,"US",nx),(0x00280030,"DS",multi([g["dy"],g["dx"]])),
            (0x00280100,"US",16),(0x00280101,"US",16),(0x00280102,"US",15),(0x00280103,"US",0),
            (0x00280301,"CS","NO"),(0x00281052,"DS","0"),(0x00281053,"DS",slope),(0x00281054,"LO","US")]
        pixels=map(x->trunc(UInt16,clamp(Float64(abs(x))/Float64(peaks[i])*65535,0,65535)),image)
        path=joinpath(dir,"image-"*lpad(i,4,'0')*".dcm")
        write_instance(path,fields,pixels,sop)
        verify(path,fields,pixels,sop)
    end
    if length(images)>1
        ZipArchives.ZipWriter(joinpath(folder,"dicom.zip")) do z
            for name in sort(readdir(dir))
                ZipArchives.zip_writefile(z,name,read(joinpath(dir,name)))
            end
        end
    end
    (;count=length(images),slope=independent ? parse.(Float64,slopes) : parse(Float64,first(slopes)))
end
end
