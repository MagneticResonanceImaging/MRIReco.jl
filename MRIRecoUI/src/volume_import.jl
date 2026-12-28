# Included in the isolated MRD reader. Never serialize a block to the browser.
using ..MRIRecoUI: Volume3D, Radial3D, Spiral3D
import LinearAlgebra
const V3=Volume3D
const VOLUME_UNITS=("cycles/pixel","cycles/m","rad/pixel","rad/m","grid")
const VOLUME_TAGS=("MRIRecoUI.xyz.3d","MRIRecoUI.stars.3d","MRIRecoUI.spirals.3d")

function scale_volume!(nodes,grid,fov,unit)
    require(unit in VOLUME_UNITS,:units)
    for i in axes(nodes,1)
        scale=unit=="grid" ? 1/grid[i] : endswith(unit,"/m") ? fov[i]/(1000grid[i]) : 1.0
        startswith(unit,"rad") && (scale/=2pi)
        a=selectdim(nodes,1,i)
        a .*= scale
        require(all(x->isfinite(x) && abs(x)<=0.500001,a),:scale)
    end
    nodes
end

function volume_geometry(meta,pose)
    grid=Tuple(Int.(meta.grid))
    fov=Tuple(Float64.(meta.fov))
    position=nothing
    if !isnothing(pose) && !isnothing(pose.z)
        directions=(pose.x,pose.y,pose.z)
        r=hcat(collect.(directions)...)
        if LinearAlgebra.det(r)>0
            origin=collect(pose.center)-r*collect((grid .- 1).*fov./grid./2)
            position=V3.Pose(directions,Tuple(origin))
        end
    end
    V3.Geometry(grid,fov;pose=position)
end

function volume_block(rows,meta,lines;unit="",family=:other)
    require(!isempty(lines) && meta.grid[3]>1,:geometry)
    base=rows[first(lines).index].head
    nc=Int(base.active_channels)
    nd=Int(base.trajectory_dimensions)
    n=sum(l.width for l in lines)
    cart=meta.kind=="cartesian"
    require(cart ? nd==0 : nd in (2,3),:nodes)
    require(1<=nc<=64 && n*(8nc+4nd)+length(lines)*512<=128MiB,:budget)
    ids=[64(i-1)+j for (i,w) in enumerate(base.channel_mask) for j in 0:63 if isodd(w>>j)]
    isempty(ids) && (ids=collect(0:nc-1))
    require(length(ids)==nc,:mask)
    center=something(get(meta,:partitionCenter,nothing),meta.grid[3]÷2)
    shift=nd==3 ? 0 : meta.grid[3]÷2-center
    data=Matrix{ComplexF32}(undef,n,nc)
    nodes=Matrix{Float32}(undef,nd,n)
    records=V3.Readout[]
    start=1
    pose=spatial_pose(base)
    dt=Float64(base.sample_time_us)
    for l in lines
        raw=rows[l.index]
        h=raw.head
        require(signature(h)==signature(base) && category(h)==:image &&
            (h.idx.slice,h.idx.contrast,h.idx.repetition)==(base.idx.slice,base.idx.contrast,base.idx.repetition),:mixed)
        require(same_pose(pose,spatial_pose(h)),:geometry)
        require(h.sample_time_us==dt && dt>=0 && isfinite(dt),:timing)
        ns=Int(h.number_of_samples)
        require(length(raw.data)==2ns*nc && length(raw.traj)==nd*ns,:nodecount)
        src=range(l.start;step=l.step,length=l.width)
        dest=start:start+l.width-1
        source=reshape(reinterpret(ComplexF32,raw.data),ns,nc)
        @views data[dest,:].=source[src,:]
        if nd>0
            xyz=reshape(raw.traj,nd,ns)
            @views nodes[:,dest].=xyz[:,src]
        end
        push!(records,V3.Readout(ordinal=l.index-1,readout=l.y,partition=l.z+shift,
            offset=start,count=l.width,center=Int(h.center_sample),reversed=l.step<0,
            discarded=(Int(h.discard_pre),Int(h.discard_post))))
        start+=l.width
    end
    geometry=volume_geometry(meta,pose)
    if cart
        sampling=V3.Cartesian()
        rawunit=:grid
    else
        scale_volume!(nodes,geometry.grid,geometry.fov_mm,unit)
        rawunit=(:cycles_per_voxel,:cycles_per_m,:rad_per_voxel,:rad_per_m,:grid)[findfirst(==(unit),VOLUME_UNITS)]
        if nd==2
            require(family in (:stars,:spirals),:stack)
            sampling=V3.Stack(family,nodes)
        else
            sampling=V3.Explicit(family,nodes)
        end
    end
    transforms=Symbol[]
    any(r->sum(r.discarded)>0,records) && push!(transforms,:trim)
    any(r->r.reversed,records) && push!(transforms,:reverse)
    perm=invperm(sortperm([l.index for l in lines]))
    !issorted(perm) && push!(transforms,:permute)
    !cart && unit!="cycles/pixel" && push!(transforms,:scale)
    provenance=V3.Provenance(source=cart ? :grid : :embedded,raw_units=rawunit,
        transforms=Tuple(transforms),permutation=perm)
    group=V3.Group(acquisition=Int(base.idx.slice),echo=Int(base.idx.contrast),repetition=Int(base.idx.repetition))
    V3.Block(group,geometry,ids,records,data,sampling,provenance;dwell_us=dt>0 ? dt : nothing)
end

function volume_review(b;limit=768)
    require(1<=limit<=1024,:budget)
    n=size(b.signal,1)
    indices=limit==1 ? [1] : round.(Int,range(1,n,length=min(n,limit)))
    points=NTuple{3,Float32}[]
    low=fill(Inf,3)
    high=fill(-Inf,3)
    gram=zeros(3,3)
    sums=zeros(3)
    cursor=1
    for (i,row) in enumerate(b.rows)
        xyz=V3.coordinates(b,i)
        for j in axes(xyz,2)
            for a in 1:3
                x=Float64(xyz[a,j])
                low[a]=min(low[a],x)
                high[a]=max(high[a],x)
                sums[a]+=x
                for k in 1:3
                    gram[a,k]+=x*xyz[k,j]
                end
            end
            if cursor<=length(indices) && row.offset+j-1==indices[cursor]
                push!(points,ntuple(a->Float32(xyz[a,j]),3))
                cursor+=1
            end
        end
    end
    cov=LinearAlgebra.Symmetric(gram/n-(sums/n)*(sums/n)')
    require(LinearAlgebra.eigmin(cov)>max(1e-14,LinearAlgebra.eigmax(cov)*1e-10),:coverage)
    repeated=nothing
    if b.sampling isa V3.Stack
        # Different in-plane paths can still be represented as explicit XYZ,
        # but they cannot be treated as a single repeated planar operator.
        reference=Dict{Int,Int}()
        repeated=true
        for (i,r) in enumerate(b.rows)
            j=get!(reference,r.readout,i)
            prev=b.rows[j]
            if prev.count!=r.count || !isapprox(view(b.sampling.xy,:,V3.samples(prev)),
                                                view(b.sampling.xy,:,V3.samples(r));rtol=1e-6,atol=1e-7)
                repeated=false
            end
        end
        repeated &= length(b.rows)==length(reference)*length(unique(r.partition for r in b.rows))
    end
    kind=b.sampling isa V3.Cartesian ? :cartesian : b.sampling.family
    (;kind,repeated,dwell=something(b.dwell_us,0.0),radial=Radial3D.review(b),spiral=Spiral3D.review(b),spacing=V3.spacing(b.geometry),patient=!isnothing(b.geometry.pose),samples=n,
      channels=length(b.channels),low,high,points,partitions=length(unique(r.partition for r in b.rows)))
end

function volume_reports(rows,meta,selection,working,unit,family)
    meta.grid[3]>1 || return nothing
    reports=NamedTuple[]
    for lines in selection.plans
        result=try
            require(!isnothing(lines),:profiles)
            require(working+sum(l.width for l in lines)*(8Int(rows[first(lines).index].head.active_channels)+12)+512length(lines)<=MAX_WORK,:budget)
            b=volume_block(rows,meta,lines;unit,family)
            volume_review(b;limit=min(768,8192÷length(selection.plans)))
        catch err
            err isa Rejected || err isa ArgumentError || rethrow()
            (;block=err isa Rejected ? err.reason : :geometry)
        end
        push!(reports,result)
    end
    (;reports,unit,family)
end
