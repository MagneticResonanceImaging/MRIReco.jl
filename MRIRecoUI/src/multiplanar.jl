# V01 serves three orthogonal slices per request. No volume leaves Julia.
module Multiplanar
using ..MRIRecoUI: volume_job, cached_plane
using ..Radial3D: object
using ..Volume3D: Geometry, Pose, spacing

const MARKER = (32,29,44)
const FIXTURE = Geometry((112,88,64),(168.,154.,128.);
    pose=Pose(((1,0,0),(0,1,0),(0,0,1)),(-82.5,-75.25,-62.)))
const PLANES = ((1,2,3),(1,3,2),(2,3,1))
const MAX_SIDE = 512

# Analytic Cartesian phantom. Two phase-sensitive channels share a unit RSS profile.
function phantom(i,j,k,channel,echo)
    x,y,z = (i-56)/43, (j-44)/37, (k-32)/28
    r = x*x+y*y+z*z
    m = ((i-MARKER[1])/5)^2+((j-MARKER[2])/4)^2+((k-MARKER[3])/3)^2
    level = if m<=1
        1-0.25m
    elseif r>1
        0.
    elseif r>0.85
        0.76
    elseif ((x-0.27)/0.31)^2+((y-0.15)/0.27)^2+((z+0.16)/0.36)^2<1
        0.19
    elseif ((x+0.29)/0.14)^2+((y-0.32)/0.22)^2+((z+0.2)/0.25)^2<1
        0.64
    else
        0.46+0.06cospi(2r)
    end
    echo==2 && (level*=0.68+0.12z)
    channel==0 && return ComplexF32(level)
    weight = sqrt(0.5+(channel==1 ? -0.34 : 0.34)*x)
    ComplexF32(level*weight*cis(1.7x-0.9y+0.6z+0.35channel+0.4echo))
end

function source(d,run)
    if run==0
        d.state==:idle || return nothing
        return (;geometry=FIXTURE,channels=2,echoes=2,peak=1f0,data=nothing)
    end
    d.id==run && d.state==:ready && !isnothing(d.file) && d.file.depth>1 || return nothing
    f=d.file
    g=Geometry((f.dims...,f.depth),Tuple(f.fov))
    data=d.result.volume
    blocks=f.channels==1 ? 1 : 1+f.channels
    size(data)==(f.dims...,f.depth*blocks) || return nothing
    lesson=volume_job(f) && f.example
    (;geometry=g,channels=f.channels,echoes=lesson ? 2 : 1,peak=lesson ? 2f0 : d.result.peak,data)
end

@inline function value(src,p,channel,echo)
    isnothing(src.data) && return phantom(p...,channel,echo)
    echo==2 && return object(p...,channel,src.channels)
    block=src.channels==1 ? 0 : channel
    src.data[p[1],p[2],p[3]+block*src.geometry.grid[3]]
end

function plane(src,pos,channel,echo,phase,axes)
    u,v,w=axes
    grid=src.geometry.grid
    width,height=min(grid[u],MAX_SIDE),min(grid[v],MAX_SIDE)
    codes=Matrix{UInt16}(undef,width,height)
    index(i,n,m)=1+fld((2i-1)*n,2m)
    for j in 1:height, i in 1:width
        a,b=index(i,grid[u],width),index(j,grid[v],height)
        p=ntuple(d->d==w ? pos[d] : d==u ? a : b,3)
        z=value(src,p,channel,echo)
        code=phase ? (abs(z)<=src.peak*1f-5 ? 0 : round(Int,32768+32767*angle(z)/pi)) :
                     round(Int,65535*clamp(abs(z)/src.peak,0,1))
        codes[i,j]=hton(UInt16(code))
    end
    (;width,height,pixels=bytes2hex(reinterpret(UInt8,vec(codes))))
end

function render(src,pos,channel,echo,phase;cache=nothing,run=0)
    isnothing(src) && return nothing
    g=src.geometry
    all(1 .<= pos .<= g.grid) || return nothing
    (src.channels==1 ? channel==1 : 0<=channel<=src.channels) || return nothing
    1<=echo<=src.echoes && !(channel==0 && phase) || return nothing
    voxel=spacing(g)
    delta=(pos .- 1).*voxel
    mm=isnothing(g.pose) ? delta : ntuple(i->g.pose.origin[i]+sum(g.pose.directions[j][i]*delta[j] for j in 1:3),3)
    z=value(src,pos,channel,echo)
    intensity=phase ? (abs(z)<=src.peak*1f-5 ? nothing : angle(z)) : abs(z)
    planes=map(PLANES) do axes
        isnothing(cache) && return plane(src,pos,channel,echo,phase,axes)
        u,v,w=axes
        key=(:mpr,run,w,pos[w],channel,echo,phase)
        pixels=cached_plane(cache,run,key) do
            plane(src,pos,channel,echo,phase,axes).pixels
        end
        (;width=min(g.grid[u],MAX_SIDE),height=min(g.grid[v],MAX_SIDE),pixels)
    end
    (;g.grid,voxel,mm,pos,channel,echo,phase,intensity,planes)
end

function request(s,message)
    parts=split(message,':')
    length(parts)==9 || return nothing
    args=tryparse.(Int,parts[2:end])
    any(isnothing,args) && return nothing
    seq,run,channel,echo,mode,x,y,z=args
    seq>=0 && run>=0 && mode in (0,1) || return nothing
    src=lock(s.lock) do
        base=source(s.demo,run)
        if channel>=0 || isnothing(base) || run==0
            return base
        end
        result=s.sense.result
        !isnothing(result) && hasproperty(result,:maps) && -channel<=size(result.maps,4)+1 || return nothing
        if channel==-1 && ndims(result.image)==4
            echo in axes(result.image,4) || return nothing
            data=selectdim(result.image,4,echo)
        else
            data=channel==-1 ? result.image : selectdim(result.maps,4,-channel-1)
        end
        (;base...,data,channels=1,echoes=1,peak=channel==-1 ? result.peak : 1f0)
    end
    cache=run>0 && channel>=0 && hasproperty(s.demo,:cache) ? s : nothing
    if channel<0
        run>0 || return nothing
        channel=echo=1
    end
    view=render(src,(x,y,z),channel,echo,mode==1;cache,run)
    (;seq,run,view)
end
end
