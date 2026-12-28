"""Format-independent contracts for a single Fourier-encoded volume per block."""
module Volume3D

using LinearAlgebra: I, det

const VERSION_ID = 1
const Grid = NTuple{3,Int}
const Point = NTuple{3,Float64}

check(ok, reason) = ok || throw(ArgumentError(reason))
positive(x) = isfinite(x) && x > 0

"""Columns of the voxel-to-patient direction matrix and voxel (1,1,1) in LPS mm."""
struct Pose
    directions::NTuple{3,Point}
    origin::Point
    function Pose(directions, origin)
        axes = convert(NTuple{3,Point},directions)
        r = hcat(collect.(axes)...)
        check(isapprox(r' * r,I;atol=1e-5) && det(r)>0, "Invalid direction cosines")
        check(all(isfinite,origin), "Nonfinite origin")
        new(axes,origin)
    end
end

struct Geometry
    grid::Grid
    fov_mm::Point
    pose::Union{Nothing,Pose}
    function Geometry(grid, fov_mm; pose=nothing)
        check(all(>(1),grid), "Expected three spatial encoding dimensions")
        check(all(positive,fov_mm), "Invalid field of view")
        new(grid,fov_mm,pose)
    end
end
spacing(g::Geometry) = g.fov_mm ./ g.grid

"""Anonymous acquisition identity and zero-based group counters."""
Base.@kwdef struct Group
    acquisition::Int
    encoding::Int = 0
    measurement::Int = 0
    echo::Int = 0
    repetition::Int = 0
    frame::Int = 0
end

"""Offset indexes packed, retained samples. Center indexes the original ADC readout."""
Base.@kwdef struct Readout
    ordinal::Int
    readout::Int
    partition::Int = 0
    shot::Int = 0
    offset::Int
    count::Int
    center::Union{Nothing,Int} = nothing
    discarded::NTuple{2,Int} = (0,0)
    reversed::Bool = false
    timestamp_us::Union{Nothing,Float64} = nothing
end

abstract type Sampling end

"""Zero-based phase and partition counters on a centered lattice."""
struct Cartesian <: Sampling end

"""Planar ADC coordinates and a Fourier-encoded partition counter per readout."""
struct Stack{T<:Union{Float32,Float64}} <: Sampling
    family::Symbol
    xy::Matrix{T}
end

"""One ordered coordinate triple per retained sample, in cycles per voxel."""
struct Explicit{T<:Union{Float32,Float64}} <: Sampling
    family::Symbol
    xyz::Matrix{T}
end

"""Normalized input metadata. A permutation maps canonical rows to source rows."""
Base.@kwdef struct Provenance
    source::Symbol
    raw_units::Symbol
    transforms::Tuple{Vararg{Symbol}} = ()
    permutation::Vector{Int} = Int[]
end

struct Block{T<:Union{Float32,Float64},S<:Sampling,A<:AbstractMatrix{Complex{T}}}
    group::Group
    geometry::Geometry
    channels::Vector{Int}
    rows::Vector{Readout}
    signal::A
    sampling::S
    provenance::Provenance
    dwell_us::Union{Nothing,Float64}
    te_ms::Union{Nothing,Float64}
    adc_us::Union{Nothing,Vector{Float64}}

    function Block(group,geometry,channels,rows,signal::AbstractMatrix{Complex{T}},
                   sampling::S,provenance; dwell_us=nothing,te_ms=nothing,adc_us=nothing
                   ) where {T<:Union{Float32,Float64},S<:Sampling}
        block = new{T,S,typeof(signal)}(group,geometry,collect(channels),collect(rows),signal,
                                        sampling,provenance,dwell_us,te_ms,adc_us)
        validate(block)
    end
end

"""Pack a regular [sample, readout, channel] array without copying its signal."""
function Block(group,geometry,channels,rows,signal::AbstractArray{<:Complex,3},
               sampling::Sampling,provenance;kwargs...)
    ns,nr,nc = size(signal)
    check(nr==length(rows) && all(r->r.count==ns,rows), "Dense readout lengths disagree")
    Block(group,geometry,channels,rows,reshape(signal,:,nc),sampling,provenance;kwargs...)
end

"""Build a block from aligned 3D arrays. Reject swapped readout and sample axes."""
function dense_block(group,geometry,channels,rows,signal::AbstractArray{<:Complex,3},
                     family::Symbol,nodes::Array{<:Union{Float32,Float64},3},provenance;kwargs...)
    ns,nr,_ = size(signal)
    planar = family in (:stars,:spirals)
    components = planar ? 2 : 3
    check(size(nodes)==(components,ns,nr), "Signal and trajectory axes disagree")
    packed = reshape(nodes,components,:)
    sampling = planar ? Stack(family,packed) : Explicit(family,packed)
    Block(group,geometry,channels,rows,signal,sampling,provenance;kwargs...)
end

"""Map retained sample positions back to zero-based indices before trimming."""
function adc_indices(r::Readout)
    first = r.discarded[1]
    last = Base.checked_add(first,r.count-1)
    r.reversed ? (last:-1:first) : (first:1:last)
end

samples(row::Readout) = row.offset:Base.checked_add(row.offset,row.count-1)
signalview(b::Block,i) = @view b.signal[samples(b.rows[i]),:]
source_rows(b::Block) = isempty(b.provenance.permutation) ? collect(eachindex(b.rows)) :
                         copy(b.provenance.permutation)
canonical_rows(b::Block) = invperm(source_rows(b))

function xspan(row,nx)
    check(!isnothing(row.center), "Cartesian center required")
    c = row.reversed ? row.count-1-(row.center-row.discarded[1]) : row.center-row.discarded[1]
    check(0<=c<row.count, "Missing retained Cartesian center")
    start = nx÷2+1-c
    check(start>0 && row.count<=nx-start+1, "Readout outside encoded grid")
    start:start+row.count-1
end

function validate(b::Block)
    Base.require_one_based_indexing(b.signal)
    g = b.group
    check(min(g.acquisition,g.encoding,g.measurement,g.echo,g.repetition,g.frame)>=0,
          "Invalid group counters")
    ns,nc = size(b.signal)
    check(nc==length(b.channels)>0 && allunique(b.channels) && all(>=(0),b.channels),
          "Invalid hardware channel IDs")
    check(ns>0 && !isempty(b.rows), "Empty acquisition")
    check(isnothing(b.dwell_us) || positive(b.dwell_us), "Invalid dwell time")
    check(isnothing(b.te_ms) || isfinite(b.te_ms) && b.te_ms>=0, "Invalid echo time")
    check(isnothing(b.adc_us) || length(b.adc_us)==ns && all(isfinite,b.adc_us), "Invalid ADC times")
    p = b.provenance
    check(all(t->t in (:endian,:precision,:reshape,:permute,:join,:trim,:reverse,:scale,
                      :rotate,:shift,:component_order,:polarity,:channel_order),p.transforms),
          "Unknown normalization transform")
    check(p.source in (:embedded,:measured,:nominal,:generated,:grid), "Unknown coordinate source")
    check(p.raw_units in (:cycles_per_voxel,:cycles_per_m,:rad_per_m,:rad_per_voxel,:grid),
          "Unknown source units")
    check(isempty(p.permutation) || length(p.permutation)==length(b.rows) && isperm(p.permutation),
          "Non-bijective readout mapping")
    nx,ny,nz = b.geometry.grid
    s = b.sampling
    cart = s isa Cartesian
    if cart
        check(p.source==:grid && p.raw_units==:grid, "Expected Cartesian grid provenance")
        check(allunique((r.partition,r.readout) for r in b.rows), "Repeated Cartesian line")
    else
        check(p.source!=:grid, "Missing ADC provenance")
        if s isa Stack
            check(s.family in (:stars,:spirals), "Unsupported stack family")
            check(size(s.xy)==(2,ns) && all(isfinite,s.xy), "Invalid planar coordinates")
            check(any(r->r.partition!=first(b.rows).partition,b.rows), "Expected multiple partitions")
        elseif s isa Explicit
            check(s.family in (:radial,:spiral,:cones,:other), "Unsupported volumetric family")
            check(size(s.xyz)==(3,ns) && all(isfinite,s.xyz), "Invalid volumetric coordinates")
            zmin,zmax = extrema(@view s.xyz[3,:])
            check(zmin<zmax, "Constant kz is not a volume")
        else
            throw(ArgumentError("Unknown sampling contract"))
        end
    end
    check(allunique(r.ordinal for r in b.rows), "Repeated source ordinal")
    check(allunique((r.partition,r.shot,r.readout) for r in b.rows), "Repeated readout key")
    next = 1
    for r in b.rows
        check(min(r.ordinal,r.partition,r.shot,r.readout,r.discarded...)>=0 &&
              r.offset==next && 0<r.count<=ns-next+1, "Invalid packed readout")
        next = Base.checked_add(next,r.count)
        raw = Base.checked_add(r.count,Base.checked_add(r.discarded...))
        check(isnothing(r.center) || 0<=r.center<raw, "Invalid ADC center")
        check(isnothing(r.timestamp_us) || isfinite(r.timestamp_us) && r.timestamp_us>=0,
              "Invalid timestamp")
        if cart || s isa Stack
            check(r.partition<nz, "Invalid partition")
        end
        if cart
            check(r.readout<ny, "Invalid phase index")
            xspan(r,nx)
        end
        if !isnothing(b.adc_us)
            indices = samples(r)
            for j in first(indices)+1:last(indices)
                check(r.reversed ? b.adc_us[j]<b.adc_us[j-1] : b.adc_us[j]>b.adc_us[j-1],
                      "ADC order mismatch")
            end
        end
    end
    check(next-1==ns && all(isfinite,b.signal), "Invalid retained signal")
    if cart
        check(any(r->r.partition!=first(b.rows).partition,b.rows), "Expected multiple partitions")
    end
    b
end

"""Return only the requested readout, expressed in reconstruction axes."""
function coordinates(b::Block,i)
    r = b.rows[i]
    s = b.sampling
    s isa Explicit && return @view s.xyz[:,samples(r)]
    nx,ny,nz = b.geometry.grid
    z = (r.partition-nz÷2)/nz
    if s isa Stack
        return vcat(@view(s.xy[:,samples(r)]),fill(eltype(s.xy)(z),1,r.count))
    end
    out = Matrix{Float64}(undef,3,r.count)
    for (j,x) in enumerate(xspan(r,nx))
        out[:,j] .= ((x-1-nx÷2)/nx,(r.readout-ny÷2)/ny,z)
    end
    out
end

"""Checked payload sizes. Excludes solver workspace, allocator and FFT plans."""
function memory(grid::Grid,channels::Int; precision=Float32)
    check(all(>(1),grid) && channels>0 && precision in (Float32,Float64), "Invalid memory request")
    voxels = foldl(Base.checked_mul,grid)
    volume = Base.checked_mul(voxels,sizeof(Complex{precision}))
    stack = Base.checked_mul(volume,channels)
    rss = Base.checked_mul(voxels,sizeof(precision))
    (;voxels,volume,stack,rss,mask=Base.checked_mul(cld(voxels,64),8),
      input_output_rss=Base.checked_add(Base.checked_mul(stack,2),rss))
end

function acquired_mask(b::Block; max_bytes=64*1024^2)
    check(b.sampling isa Cartesian, "Expected Cartesian sampling")
    grid = b.geometry.grid
    check(memory(grid,1).mask<=max_bytes, "Mask exceeds budget")
    mask = falses(grid)
    for r in b.rows
        mask[xspan(r,grid[1]),r.readout+1,r.partition+1] .= true
    end
    mask
end

end
