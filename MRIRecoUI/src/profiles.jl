# Included by MRDReader. A plan addresses original records without copying signal.
const AUXILIARY = M.ACQ_IS_NAVIGATION_DATA | M.ACQ_IS_PHASECORR_DATA |
    M.ACQ_IS_HPFEEDBACK_DATA | M.ACQ_IS_DUMMYSCAN_DATA | M.ACQ_IS_RTFEEDBACK_DATA |
    M.ACQ_IS_SURFACECOILCORRECTIONSCAN_DATA | M.ACQ_IS_PHASE_STABILIZATION
flag(h, mask) = !iszero(h.flags & mask)

function category(h)
    flag(h,M.ACQ_IS_NOISE_MEASUREMENT) && return :noise
    flag(h,M.ACQ_IS_PHASE_STABILIZATION_REFERENCE) && return :reference
    flag(h,AUXILIARY) && return :auxiliary
    flag(h,M.ACQ_IS_PARALLEL_CALIBRATION) &&
        !flag(h,M.ACQ_IS_PARALLEL_CALIBRATION_AND_IMAGING) && return :reference
    :image
end

function signature(h)
    i = h.idx
    (h.measurement_uid, i.average, i.phase, i.set, i.segment, Tuple(i.user),
     h.active_channels, Tuple(h.channel_mask), h.trajectory_dimensions)
end

function plan_group(rows, indices, meta)
    cart = meta.kind == "cartesian"
    nx,ny,nz = meta.grid
    base = rows[first(indices)].head
    mask_count = sum(count_ones,base.channel_mask)
    mask_count in (0,Int(base.active_channels)) || return :mask
    locations = Set{Tuple{Int,Int}}()
    lines = NamedTuple[]
    trimmed = reversed = combined = 0
    for index in indices
        h = rows[index].head
        signature(h) == signature(base) || return :mixed
        n = Int(h.number_of_samples)
        lo,hi = Int(h.discard_pre), n-1-Int(h.discard_post)
        lo <= hi || return :discard
        center = Int(h.center_sample)
        lo <= center <= hi || return :center
        rev = flag(h,M.ACQ_IS_REVERSE)
        width = hi-lo+1
        offset = rev ? hi-center : center-lo
        y,z = Int(h.idx.kspace_encode_step_1),Int(h.idx.kspace_encode_step_2)
        x = nx÷2-offset
        if cart
            h.trajectory_dimensions == 0 || return :nodes
            0 <= y < ny && 0 <= z < nz && 0 <= x && x+width <= nx || return :bounds
            (y,z) in locations && return :duplicate
            push!(locations,(y,z))
        end
        trimmed += n-width
        reversed += rev
        combined += flag(h,M.ACQ_IS_PARALLEL_CALIBRATION_AND_IMAGING)
        # Julia record and sample indices are one-based. Grid offsets are zero-based.
        push!(lines,(; index, start=1+(rev ? hi : lo), step=rev ? -1 : 1,
                      width, offset, x=cart ? x : nothing, y, z))
    end
    cart && sort!(lines, by=l->(l.z,l.y))
    complete = cart && length(lines)==ny*nz && all(l->l.width==nx,lines)
    dt = Float64(base.sample_time_us)
    dwell = isfinite(dt) && dt>0 && reversed==0 &&
        all(i->rows[i].head.sample_time_us==dt,indices) ? dt : 0.0
    pose = spatial_pose(base)
    all(i->same_pose(pose,spatial_pose(rows[i].head)),indices) || (pose=nothing)
    preview = (; pose, trimmed, reversed, combined, complete, dwell, channels=Int(base.active_channels),
               widths=extrema(l.width for l in lines), centers=extrema(l.offset for l in lines))
    (; lines, preview)
end

# Reserve room for the input grid, reconstruction workspace, packed output,
# receiver copy, Cartesian coordinates and indexing before any dense allocation.
function reconstruction_bytes(grid,c)
    prod(Int64.(grid)) * (64c+64)
end

function direct_block(meta, preview; working=0)
    meta.kind == "cartesian" || return :trajectory
    1 <= preview.channels <= 64 || return :channels
    preview.complete || return :partial
    all(x -> 2 <= x <= 1024,meta.grid[1:2]) && 1 <= meta.grid[3] <= 1024 || return :size
    reconstruction_bytes(meta.grid,preview.channels) + working <= MAX_WORK || return :budget
    nothing
end

function profile_plans(rows, meta; working=0)
    groups = Dict{NTuple{3,Int},Vector{Int}}()
    noise,reference,auxiliary = Int[],Int[],Int[]
    for (index,row) in enumerate(rows)
        kind = category(row.head)
        if kind == :image
            i = row.head.idx
            key = (Int(i.slice),Int(i.contrast),Int(i.repetition))
            push!(get!(Vector{Int},groups,key),index)
        else
            push!(kind == :noise ? noise : kind == :reference ? reference : auxiliary,index)
        end
    end
    options,plans = NamedTuple[],Any[]
    # Bound the summary sent to paired tabs even for highly fragmented scans.
    problem = isempty(groups) ? :empty : length(groups)>256 ? :many : nothing
    if isnothing(problem)
        for key in sort!(collect(keys(groups)))
            indices = groups[key]
            result = plan_group(rows,indices,meta)
            blocked = result isa Symbol
            push!(options,(; key, count=length(indices), problem=blocked ? result : nothing,
                           block=blocked ? :invalid : direct_block(meta,result.preview; working),
                           buffers=blocked || !result.preview.complete ? nothing :
                               reconstruction_bytes(meta.grid,result.preview.channels),
                           preview=blocked ? nothing : result.preview))
            push!(plans,blocked ? nothing : result.lines)
        end
    end
    counts = (; noise=length(noise), reference=length(reference), auxiliary=length(auxiliary),
              image=length(rows)-length(noise)-length(reference)-length(auxiliary))
    (; report=(; counts, options, problem), plans, noise, reference, auxiliary)
end
