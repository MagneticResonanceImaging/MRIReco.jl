# Included in both isolated readers. Coordinates are 2 x samples x profiles.
# Never use a step between spokes as a sample spacing.
function sampling_report(nodes, dwell, source; radial=false, normalized=true)
    _,ns,np = size(nodes)
    ns>=2 && np>=1 && all(isfinite,nodes) || throw(Rejected(:coordinates))
    isfinite(dwell) && 0<dwell<=1e6 || throw(Rejected(:timing))
    lo,hi,rmax = Inf,0.0,0.0
    spokes = ordered = true
    diverse = false
    direction = (0.0,0.0)
    spiral_ok = ns>=8
    central = 0
    for p in 1:np
        j = argmax(i->hypot(nodes[1,i,p],nodes[2,i,p]),1:ns)
        a,b = Float64(nodes[1,j,p]),Float64(nodes[2,j,p])
        r = hypot(a,b)
        rmax = max(rmax,r)
        spokes &= r>0
        if p==1
            direction = (a,b)
        else
            diverse |= abs(a*direction[2]-b*direction[1]) > 1e-4*r*hypot(direction...)
        end
        # A full spoke may start at negative k. Require monotone progression
        # along its own axis, irrespective of the dominant endpoint.
        ex = Float64(nodes[1,end,p])-nodes[1,1,p]
        ey = Float64(nodes[2,end,p])-nodes[2,1,p]
        central += count(i->hypot(nodes[1,i,p],nodes[2,i,p])<=0.1,1:ns)
        turn = 0.0
        sense = 0
        previous = hypot(Float64(nodes[1,1,p]),Float64(nodes[2,1,p]))
        spiral_ok &= previous<=0.1r
        for i in 1:ns
            x,y = Float64(nodes[1,i,p]),Float64(nodes[2,i,p])
            normalized && max(abs(x),abs(y))>0.5 && throw(Rejected(:scale))
            spokes &= abs(a*y-b*x) <= 2e-5*r*r
            i==1 && continue
            dx,dy = x-nodes[1,i-1,p],y-nodes[2,i-1,p]
            if spiral_ok
                radius = hypot(x,y)
                angle = atan(x*dy-y*dx,(x-dx)*x+(y-dy)*y)
                spiral_ok &= radius+1e-6*r>=previous
                if previous>1e-6*r && abs(angle)>1e-6
                    sense==0 && (sense=sign(angle))
                    spiral_ok &= sense*angle>0 && abs(angle)<pi/2
                    turn+=abs(angle)
                end
                previous=radius
            end
            ordered &= dx*ex+dy*ey>0
            step = hypot(dx,dy)
            lo,hi = min(lo,step),max(hi,step)
            radial && (step==0 || a*dx+b*dy<=0) && throw(Rejected(:ordering))
        end
        spiral_ok &= turn>=pi
    end
    hi>0 && (!radial || spokes) || throw(Rejected(:coordinates))
    # Bounded preview only. Retain every coordinate for the actual file.
    preview = [[(nodes[1,i,p],nodes[2,i,p]) for i in unique(round.(Int,range(1,ns,length=min(ns,24))))]
               for p in unique(round.(Int,range(1,np,length=min(np,64))))]
    (; source,normalized,spiral_ok,spokes,ordered,diverse,central,count=ns*np,ns,np,dwell,lo,hi,rmax,
       variable=hi-lo>max(1e-7,hi*1e-3),preview)
end

# Shared by inspection and the reconstruction worker. Leave the Cartesian
# preparation gate intact even if a radial reconstruction is possible.
function radial_report(t,grid,channels; ordinal=true,spiral=false)
    nx,ny,nz = Int.(grid)
    reason = if !t.normalized
        :units
    elseif spiral ? !t.spiral_ok : (!t.spokes || !t.diverse || t.np<2)
        :geometry
    elseif (!spiral && !t.ordered) || !ordinal || t.lo<=0
        :order
    elseif nz!=1 || !all(n->8<=n<=1024 && iseven(n),(nx,ny)) || t.rmax*max(nx,ny)<1
        :grid
    elseif !(1<=channels<=64) || t.count>1_000_000 || t.count*channels>16_777_216 ||
           nx*ny*(channels+1)>16_777_216
        :budget
    else
        nothing
    end
    (; t...,spiral,radialBlock=reason)
end
