# F08. Compact controller options only. Files are derived from reviewed inputs.
function echo_maps(spec)
    parts=split(replace(spec,"/rad/s/"=>"/radps/"),'/')
    length(parts)==8 && parts[1]=="maps" && parts[end]=="registered" || error("Confirm map registration")
    _,coils,mode,unit,sign,origin,offset,_=parts
    unit=="radps" && (unit="rad/s")
    coils in ("smooth","csv") && mode in ("off","uniform","shared","each") &&
        unit in ("Hz","rad/s") && sign in ("1","-1") || error("Invalid calibration")
    echo,hz=parse.(Float64,(origin,offset))
    0<=echo<65536 && isfinite(hz) && abs(hz)<=(unit=="Hz" ? 5000 : 10000pi) || error("Invalid field")
    mode!="off" || coils=="csv" || error("Empty correction")
    (;coils=String(coils),mode=String(mode),unit=String(unit),sign=String(sign),echo,hz)
end

function sensitivity_csv(raw,a)
    nx,ny=a.dims
    nc=length(a.ids)
    io=IOBuffer(raw)
    readline(io)==join((nx,ny,"X-right","Y-down",a.ids...),",") || error("Check grid and recorded receiver IDs")
    maps=Array{ComplexF32}(undef,nx,ny,nc)
    for y in 1:ny,x in 1:nx
        row=split(readline(io),',')
        length(row)==2+2nc && parse(Int,row[1])==x-1 && parse(Int,row[2])==y-1 || error("Map order")
        for c in 1:nc
            maps[x,y,c]=complex(parse(Float32,row[2c+1]),parse(Float32,row[2c+2]))
        end
    end
    eof(io) && all(isfinite,maps) || error("Invalid receiver map")
    power=sum(abs2,maps;dims=3)
    maximum(power)>0 && all(v->v==0 || abs(v-1)<0.002,power) || error("Expected normalized maps")
    maps
end

function echo_sidecar(path,suffix,limit,digests)
    file=path*suffix
    st=checked_stamp(dirname(file),file)
    !isnothing(st) && 0<st.size<=limit || error("Missing or oversized sidecar")
    bytes=open(file) do io
        stamp(stat(io))==st || error("Changed file")
        read(io,st.size)
    end
    length(bytes)==st.size && checked_stamp(dirname(file),file)==st || error("Changed sidecar")
    push!(digests,bytes2hex(SHA.sha256(bytes)))
    String(bytes)
end

function echo_field(m,a,raw)
    m.mode=="off" && return nothing
    source=m.mode=="uniform" ? "uniform" : "csv"
    payload=source=="uniform" ? string(m.hz,",0") : raw
    opt=(;nx=a.dims[1],ny=a.dims[2],dwell=a.t.dwell,samples=a.t.ns)
    args=join(("1e-5",0.1,"1e-5",0,source,m.unit,m.sign,m.echo,"registered",1,payload),'|')
    r=field_config(args,opt)
    (;map=r.map,echo=m.echo,dwell=a.t.dwell,adc=get(a,:adc,nothing))
end
