# Loaded only by the inspection worker and the MRD test suite.
module MRDReader
import MRIFiles, HDF5, FFTW
const M = MRIFiles.MRIBase
const X = MRIFiles.LightXML
const A = HDF5.API
const MiB = 1024^2
const MAX_FILE = 128MiB
const MAX_WORK = 512MiB

struct Rejected <: Exception
    reason::Symbol
end
include("sampling.jl")
require(ok, reason=:format) = ok || throw(Rejected(reason))

# A complete, asymmetric Cartesian acquisition with no identifying fields.
function example(path)
    n = 32
    reference = zeros(ComplexF32,n,n)
    reference[7:18,10:24] .= 0.5f0 + 0.2f0im
    reference[23:26,6:9] .= 1
    k = FFTW.fftshift(FFTW.fft(FFTW.ifftshift(reference)))
    params = M.minimalHeader((n,n,1),(160.0,160.0,5.0); f_res=63860000)
    params["reconSize"] = params["encodedSize"]
    params["reconFOV"] = params["encodedFOV"]
    profiles = M.Profile[]
    for j in 1:n
        head = M.AcquisitionHeader(version=1, scan_counter=j-1, number_of_samples=n,
            available_channels=1, active_channels=1, center_sample=n÷2,
            read_dir=(1,0,0), phase_dir=(0,1,0), slice_dir=(0,0,1),
            idx=M.EncodingCounters(kspace_encode_step_1=j-1))
        push!(profiles, M.Profile(head, zeros(Float32,0,0), k[:,j:j]))
    end
    MRIFiles.save(MRIFiles.ISMRMRDFile(path), M.RawAcquisitionData(params,profiles))
    reference
end

function local_object(parent, name)
    require(haskey(parent,name))
    hard = Ref(false)
    A.h5l_iterate(parent,A.H5_INDEX_NAME,A.H5_ITER_INC) do _, key, info
        unsafe_string(key) == name || return 0
        hard[] = unsafe_load(info).linktype == A.H5L_TYPE_HARD
        return 1
    end
    require(hard[], :storage)
    parent[name]
end

function dataset(group, name, cap)
    d = local_object(group,name)
    require(d isa HDF5.Dataset)
    props = HDF5.get_create_properties(d)
    try
        require(A.h5p_get_layout(props) in (A.H5D_CHUNKED,A.H5D_COMPACT,A.H5D_CONTIGUOUS) &&
                A.h5p_get_external_count(props) == 0 && A.h5p_get_nfilters(props) == 0, :storage)
    finally
        close(props)
    end
    require(ndims(d) == 1 && 1 <= length(d) <= cap, :limits)
    d
end

# The optional training calibration uses flat, bounded numeric vectors only.
function training_maps(bytes,dims)
    require(0 < length(bytes) <= 4MiB,:limits)
    HDF5.h5open(bytes,"r") do file
        function field(key,n,T)
            d = dataset(file,key,n)
            require(length(d)==n && eltype(d)==T,:profiles)
            read(d)
        end
        require(Tuple(field("grid",3,Int32))==dims,:profiles)
        ids = field("channels",dims[3],Int32)
        maps = reshape(complex.(field("real",prod(dims),Float32),
                                field("imag",prod(dims),Float32)),dims)
        (; ids,maps)
    end
end

function header(d)
    dtype = HDF5.datatype(d)
    require(A.h5t_get_class(dtype) == A.H5T_STRING)
    require(A.h5t_get_size(dtype) <= MiB && HDF5.vlen_get_buf_size(d) <= MiB, :limits)
    xml = only(read(d))
    require(isvalid(xml) && !occursin('\0',xml) && !occursin(r"<!DOCTYPE|<!ENTITY"i,xml))
    doc = X.parse_string(xml)
    try
        root = X.root(doc)
        require(X.name(root) == "ismrmrdHeader")
        require(length(root["encoding"]) == 1, :encoding)
        params = MRIFiles.GeneralParameters(doc)
        grid = params["encodedSize"]
        recon = get(params,"reconSize",nothing)
        for dims in (grid,recon)
            isnothing(dims) && continue
            require(length(dims) == 3 && all(x -> 1 <= x <= 65536, dims), :limits)
        end
        fov = params["encodedFOV"]
        require(length(fov)==3 && all(x -> isfinite(x) && x>0,fov))
        kind = lowercase(params["trajectory"])
        kind in ("cartesian","radial","goldenangle","spiral","other","epi") || (kind="other")
        identifier = get(get(params,"trajectoryDescription",Dict()),"identifier","")
        spiral = identifier=="MRIRecoUI.spiral.out.2d"
        normalized = spiral || identifier=="MRIBase.custom.2d"
        seq = get(params,"sequence_type",nothing)
        sequence = seq in ("GR","SE","IR","EP","RM") ? seq : nothing
        kz=get(params,"enc_lim_kspace_encoding_step_2",nothing)
        partitionCenter=isnothing(kz) ? nothing : kz.center
        (; grid, recon, fov, kind, normalized, sequence, spiral, partitionCenter, volumeTag=findfirst(==(identifier),VOLUME_TAGS))
    finally
        X.free(doc)
    end
end

include("spatial.jl")
include("profiles.jl")
include("volume_import.jl")
using ..MRIRecoUI: AxisInference
include("volume_arrays.jl")

function embedded_sampling(rows,meta)
    all(r->iszero(r.head.trajectory_dimensions),rows) && return nothing
    try
        base = first(rows).head
        ns = Int(base.number_of_samples)
        require(meta.grid[3]==1 && meta.kind!="cartesian" && length(rows)*ns<=4_000_000,:series)
        nodes = Array{Float32}(undef,2,ns,length(rows))
        for (p,r) in enumerate(rows)
            h,i = r.head,r.head.idx
            require(h.trajectory_dimensions==2 && h.number_of_samples==ns,:nodecount)
            require(category(h)==:image && signature(h)==signature(base) &&
                    all(iszero,(h.discard_pre,h.discard_post,i.kspace_encode_step_2)) &&
                    !flag(h,M.ACQ_IS_REVERSE) &&
                    (i.slice,i.contrast,i.repetition)==(base.idx.slice,base.idx.contrast,base.idx.repetition),:series)
            require(h.sample_time_us==base.sample_time_us,:timing)
            nodes[:,:,p] = reshape(r.traj,2,ns)
        end
        report = sampling_report(nodes,Float64(base.sample_time_us),"embedded";normalized=meta.normalized)
        ordinal = all(p->rows[p].head.idx.kspace_encode_step_1==p-1,1:length(rows))
        radial_report(report,meta.grid,Int(base.active_channels);ordinal,spiral=get(meta,:spiral,false))
    catch err
        err isa Rejected || rethrow()
        (; block=err.reason)
    end
end

function inspect(bytes::Vector{UInt8}; with_plans=false, consume=nothing, unit="", family=:other)
    require(0 < length(bytes) <= MAX_FILE, :limits)
    HDF5.h5open(bytes,"r") do file
        group = local_object(file,"dataset")
        require(group isa HDF5.Group)
        meta = header(dataset(group,"xml",1))
        d = dataset(group,"data",65536)
        expected = MRIFiles.get_hdf5type_acquisition()
        try
            require(A.h5t_equal(HDF5.datatype(d),expected) > 0)
        finally
            A.h5t_close(expected)
        end
        payload = Int(HDF5.vlen_get_buf_size(d))
        require(0 < payload <= MAX_FILE, :limits)
        # Two file images, decoded payload and copy, per-profile overhead.
        working = 2length(bytes) + 2payload + 2048length(d)
        require(working <= MAX_WORK, :limits)
        channels, samples, slices, contrasts, reps, nodes = (Set{Int}() for _ in 1:6)
        signal = 0
        rows = read(d)
        for row in rows
            h = row.head
            n, c, t = Int(h.number_of_samples), Int(h.active_channels), Int(h.trajectory_dimensions)
            require(n>0 && c>0 && t in (0,2,3) && h.encoding_space_ref == 0, :profiles)
            require(length(row.data) == 2n*c && length(row.traj) == n*t, :profiles)
            require(all(isfinite,row.data) && all(isfinite,row.traj), :profiles)
            signal += 8n*c
            push!(samples,n)
            push!(channels,length(row.data) ÷ (2n))
            push!(nodes,t)
            push!(slices,h.idx.slice)
            push!(contrasts,h.idx.contrast)
            push!(reps,h.idx.repetition)
        end
        selection = profile_plans(rows,meta; working)
        if !isnothing(meta.volumeTag)
            unit="cycles/pixel"
            family=(:other,:stars,:spirals)[meta.volumeTag]
        end
        volume=volume_reports(rows,meta,selection,working,unit,family)
        summary = (; meta..., volume, trajectory=isnothing(volume) ? embedded_sampling(rows,meta) : nothing, preparation=selection.report, profiles=length(d), channels=extrema(channels), samples=extrema(samples),
           slices=length(slices), contrasts=length(contrasts), repetitions=length(reps),
           nodes=sort!(collect(nodes)), signal, working, bytes=length(bytes))
        isnothing(consume) || return consume(rows,summary,selection.plans)
        with_plans ? (; summary, plans=selection.plans) : summary
    end
end

function inspect_example(; kwargs...)
    mktempdir() do dir
        path = joinpath(dir,"example.h5")
        example(path)
        inspect(read(path); kwargs...)
    end
end
end
