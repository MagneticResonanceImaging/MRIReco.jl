# Only the controller supplies field values. Snapshots contain scalar settings.
const FIELD_LIMIT = 8 * 1024^2
const DEFAULT_CONTROLS = (;tol=1f-5,rho=0.1f0,innerTol=1f-5,absTol=0f0)

function field_config(text,opt)
    isempty(text) && return (;controls=DEFAULT_CONTROLS,field=nothing,map=nothing)
    args = split(text,'|';limit=11)
    length(args) in (4,11) || error("Invalid controls")
    tol,rho,innerTol,absTol = parse.(Float32,args[1:4])
    1f-8<=tol<=0.1f0 && 1f-6<=rho<=100 && 1f-8<=innerTol<=0.1f0 &&
        0<=absTol<=0.1f0 || error("Invalid solver limits")
    controls = (;tol,rho,innerTol,absTol)
    length(args)==4 && return (;controls,field=nothing,map=nothing)
    source,unit,polarity,origin,confirmed,scale,raw = args[5:end]
    confirmed=="registered" && source in ("uniform","csv") || error("Confirm registration")
    unit in ("Hz","rad/s") && polarity in ("1","-1") || error("Invalid convention")
    nx,ny,dwell = opt.nx,opt.ny,opt.dwell
    nz=get(opt,:nz,1)
    echo = parse(Float64,origin)
    factor = parse(Float64,scale)
    0<dwell<=1000 && 0<=echo<=opt.samples-1 && 0<factor<=10 || error("Invalid timing or scale")
    sign = parse(Int,polarity)
    coef = sign * factor * (unit=="Hz" ? 2pi : 1)
    function voxel(f,r)
        omega = parse(Float64,f)*coef
        rate = parse(Float64,r)
        abs(omega)<=2pi*5000 && 0<=rate<=2000 || error("Invalid map values")
        ComplexF32(rate,omega)
    end
    if source=="uniform"
        pair = split(raw,',')
        length(pair)==2 || error("Expected offset and rate")
        map = fill(voxel(pair...),nz==1 ? (nx,ny) : (nx,ny,nz))
    elseif nz>1
        io=IOBuffer(String(raw))
        readline(io)=="$nx,$ny,$nz,XYZ,$unit,1/s" || error("Wrong volume axes")
        map=Array{ComplexF32}(undef,nx,ny,nz)
        for i in CartesianIndices(map)
            row=split(readline(io),',')
            length(row)==5 && Tuple(parse.(Int,row[1:3]))==Tuple(i).-1 || error("Invalid voxel order")
            map[i]=voxel(row[4],row[5])
        end
        eof(io) || error("Unexpected map rows")
    else
        io = IOBuffer(String(raw))
        readline(io)=="$nx,$ny,X-right,Y-down,$unit,1/s" || error("Wrong grid, units or axes")
        map = Matrix{ComplexF32}(undef,nx,ny)
        for y in 1:ny, x in 1:nx
            row = split(readline(io),',')
            length(row)==4 && parse(Int,row[1])==x-1 && parse(Int,row[2])==y-1 ||
                error("Invalid sample order")
            map[x,y] = voxel(row[3],row[4])
        end
        eof(io) || error("Unexpected map rows")
    end
    duration = max(echo,opt.samples-1-echo)*dwell*1e-6
    maximum(abs,map)*duration<=(nz==1 || source=="uniform" ? 8 : 1) || error("Field exceeds expansion budget")
    field = (;source=String(source),unit=String(unit),sign,echo,dwell,factor,
             hz=extrema(imag,map)./(2pi),rate=extrema(real,map),
             uniform=source=="uniform" ? parse.(Float64,split(raw,',')) : nothing,
             digest=source=="csv" ? bytes2hex(SHA.sha256(String(raw))) : nothing)
    (;controls,field,map)
end
