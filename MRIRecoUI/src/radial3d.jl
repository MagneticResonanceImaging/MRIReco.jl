"""Validated spherical sampling, planning and the G3R teaching object."""
module Radial3D
using ..Volume3D
import LinearAlgebra
const V=Volume3D
const GRID=(64,64,64)
const FOV=(160.,160.,160.)
using ..VolumeAdjoint: plan, BUDGET

function analyze(b)
    b.sampling isa V.Explicit || return nothing
    ns=first(b.rows).count
    ns>=4 && all(r->r.count==ns,b.rows) || return (;block=:length)
    # Classify the entire spoke, including center crossings and nonuniform ADC spacing.
    xyz=b.sampling.xyz
    shape=:unset
    weights=zeros(Float32,size(xyz,2))
    gram=zeros(3,3)
    for row in b.rows
        ix=V.samples(row)
        firstpoint=first(ix)
        lastpoint=last(ix)
        axis=Float64.(xyz[:,lastpoint]-xyz[:,firstpoint])
        span=LinearAlgebra.norm(axis)
        span>1e-6 || return (;block=:direction)
        axis ./= span
        gram .+= axis*axis'
        t=vec(axis'*view(xyz,:,ix))
        for (j,i) in enumerate(ix)
            sum((xyz[k,i]-axis[k]*t[j])^2 for k in 1:3)<=max(1e-6,span*1e-4)^2 ||
                return (;block=:direction)
            j>1 && t[j]<=t[j-1] && return (;block=:order)
            lo=j==1 ? t[j] : (t[j-1]+t[j])/2
            hi=j==ns ? t[j] : (t[j+1]+t[j])/2
            weights[i]=Float32((hi^3-lo^3)/3)
        end
        mode=abs(t[1])<=max(1e-6,span*1e-4) ? :out :
             t[1]<0<t[end] && min(-t[1],t[end])>span*0.05 ? :full : :invalid
        mode!=:invalid && (shape==:unset || mode==shape) || return (;block=:center)
        shape=mode
    end
    LinearAlgebra.eigmin(LinearAlgebra.Symmetric(gram))/length(b.rows)>1e-5 ||
        return (;block=:coverage)
    mass=sum(Float64,weights)
    mass>0 && isfinite(mass) || return (;block=:density)
    weights .*= Float32((shape==:out ? 4pi : 2pi)/length(b.rows))
    estimate=plan(b.geometry.grid,length(weights),length(b.channels))
    (;estimate...,mode=shape,ns,spokes=length(b.rows),weights)
end

function review(b)
    a=analyze(b)
    isnothing(a) && return nothing
    hasproperty(a,:weights) || return a
    (;a.block,a.bytes,a.mode,a.ns,a.spokes)
end

# A deterministic nested set: every fourth direction is spread over the sphere.
function lesson(mode,count,nc)
    mode in (:full,:out) && count in (1024,4096) && nc in (1,4) || error("Invalid lesson")
    ns=64
    xyz=Matrix{Float32}(undef,3,count*ns)
    for j in 0:count-1
        k=j*(4096÷count)
        z=1-2*(k+0.5)/4096
        phi=2pi*(k*((sqrt(5)-1)/2)+0.137)
        dir=(sqrt(1-z*z)*cos(phi),sqrt(1-z*z)*sin(phi),z)
        for s in 0:ns-1
            r=mode==:out ? 0.49s/(ns-1) : 0.49*(s-32)/32
            xyz[:,j*ns+s+1].=r.*dir
        end
    end
    rows=[V.Readout(ordinal=j,readout=j,offset=j*ns+1,count=ns,center=mode==:out ? 0 : 32) for j in 0:count-1]
    V.Block(V.Group(acquisition=0),V.Geometry(GRID,FOV),0:nc-1,rows,zeros(ComplexF32,count*ns,nc),
        V.Explicit(:radial,xyz),V.Provenance(source=:generated,raw_units=:cycles_per_voxel);dwell_us=2.)
end

function object(i,j,k,c,nc)
    x,y,z=(i-33)/32,(j-33)/32,(k-33)/32
    r=(x/0.68)^2+(y/0.79)^2+(z/0.7)^2
    v=(x+0.35)^2+(y-0.2)^2+(z+0.1)^2<0.019 ? 1. :
      (x-0.2)^2+(y+0.18)^2+z*z<0.06 ? 0.12 :
      r>1 ? 0. : r>0.83 ? 0.76 : 0.48
    (nc==1 || c==0) && return ComplexF32(v)
    a=(c-1)*pi/2
    q=x*cos(a)+y*sin(a)
    ComplexF32(v*sqrt((1+0.65q)/4)*cis(q+0.3c))
end
end
