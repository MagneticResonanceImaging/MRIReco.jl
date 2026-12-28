"""Evidence for centered spiral stacks and center-out volumetric windings."""
module Spiral3D
using ..Volume3D, ..VolumeAdjoint, ..Radial3D
const V=Volume3D
const NS=128

function review(b)
    s=b.sampling
    stack=s isa V.Stack && s.family==:spirals
    stack || (s isa V.Explicit && s.family!=:radial) || return nothing
    ns=first(b.rows).count
    ns>=12 && all(r->r.count==ns,b.rows) || return (;block=:arm_length)
    grid=b.geometry.grid
    estimate=VolumeAdjoint.plan(grid,size(b.signal,1),length(b.channels))
    isnothing(estimate.block) || return estimate
    planes=Dict{Int,Set{Int}}()
    arms=Dict{Int,Int}()
    handed=0
    lo,hi=Inf,-Inf
    conical=true
    for (i,r) in enumerate(b.rows)
        a=V.coordinates(b,i)
        z=last(a[3,:])
        if stack
            ids=get!(Set{Int},planes,r.partition)
            r.readout in ids && return (;block=:partitions)
            push!(ids,r.readout)
            ref=get!(arms,r.readout,i)
            isapprox(view(s.xy,:,V.samples(b.rows[ref])),view(s.xy,:,V.samples(r));rtol=1e-6,atol=1e-7) ||
                return (;block=:partitions)
        else
            abs(a[3,1])<1e-5 || return (;block=:origin)
            lo,hi=min(lo,z),max(hi,z)
        end
        radius=hypot(a[1,end],a[2,end])
        radius>1e-4 && hypot(a[1,1],a[2,1])<1e-5 || return (;block=:origin)
        turn=0.0
        for j in 2:ns
            x,y=a[1,j],a[2,j]
            u,v=a[1,j-1],a[2,j-1]
            rho=hypot(x,y)
            rho>hypot(u,v) || return (;block=:progression)
            if !stack
                conical &= abs(a[3,j]-z*rho/radius)<1e-5
                abs(a[3,j]-a[3,j-1])<=0.1 || return (;block=:progression)
            end
            j==2 && continue
            delta=atan(u*y-v*x,u*x+v*y)
            handed==0 && (handed=sign(delta))
            0<handed*delta<pi/2 || return (;block=:winding)
            turn+=abs(delta)
        end
        turn>=pi || return (;block=:winding)
    end
    if stack
        length(planes)==grid[3] && all(ids->length(ids)==length(arms),values(planes)) ||
            return (;block=:partitions)
    else
        lo < -1e-4 && hi > 1e-4 || return (;block=:extent)
    end
    isnothing(b.dwell_us) && isnothing(b.adc_us) && return (;block=:timing)
    mode=stack ? :stack : conical ? :cones : :spiral
    (;estimate...,mode,ns,profiles=length(b.rows))
end

function nodes(b)
    b.sampling isa V.Explicit && return b.sampling.xyz
    xyz=Matrix{Float32}(undef,3,size(b.signal,1))
    for (i,r) in enumerate(b.rows)
        xyz[:,V.samples(r)].=V.coordinates(b,i)
    end
    xyz
end

function lesson(mode,count,nc)
    mode in (:stack,:cones) && count in (4,16) && nc in (1,4) || error("Invalid spiral lesson")
    stack=mode==:stack
    nz=Radial3D.GRID[3]
    n=NS*count*nz
    nodes=zeros(Float32,stack ? 2 : 3,n)
    rows=V.Readout[]
    for p in 0:nz-1, arm in 0:count-1
        j=p*count+arm
        push!(rows,V.Readout(ordinal=j,readout=stack ? arm : j,partition=stack ? p : 0,
            offset=j*NS+1,count=NS,center=0))
        z=stack ? 0. : (2p+1)/nz-1
        for i in 0:NS-1
            t=i/(NS-1)
            angle=2pi*(4t+arm/count+(stack ? 0 : p*0.381966))
            q=j*NS+i+1
            nodes[1,q]=0.48t*sqrt(1-z*z)*cos(angle)
            nodes[2,q]=0.48t*sqrt(1-z*z)*sin(angle)
            stack || (nodes[3,q]=0.48t*z)
        end
    end
    sampling=stack ? V.Stack(:spirals,nodes) : V.Explicit(:cones,nodes)
    V.Block(V.Group(acquisition=0),V.Geometry(Radial3D.GRID,Radial3D.FOV),0:nc-1,rows,
        zeros(ComplexF32,n,nc),sampling,V.Provenance(source=:generated,raw_units=:cycles_per_voxel);dwell_us=2.)
end
end
