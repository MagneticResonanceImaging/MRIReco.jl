# The worker and the exported script share the scientific implementation.
const PHANTOM_SHAPE = (128,128,5)
const DEFAULT_VIEW = (3, "magnitude")

struct ViewerResult
    volume::Array{ComplexF32,3}
    peak::Float32
    versions::String
    recipe::String
end

function julia_recipe(versions;lab=nothing)
    phantom = read(joinpath(@__DIR__, "phantom.jl"), String)
    direct = read(joinpath(@__DIR__, "direct_plane.jl"), String)
    code = replace(phantom, "include(\"direct_plane.jl\")" => direct)
    code=replace(code,"include(\"reconstruction_contract.jl\")"=>read(joinpath(@__DIR__,"reconstruction_contract.jl"),String))
    sampling=read(joinpath(@__DIR__,"sampling_lab.jl"),String)
    cfg=read(joinpath(@__DIR__,"lab_options.jl"),String)
    code=replace(code,"include(\"sampling_lab.jl\")"=>sampling)
    code=replace(code,"include(\"lab_options.jl\")"=>cfg)
    call=isnothing(lab) ? "Phantom.reconstruct_stack()" : "Phantom.reconstruct_stack(;lab=$(repr(lab)))"
    check=isnothing(lab) ? "@assert maximum(abs, volume - result.source) < 2e-6" : "@assert all(isfinite,volume)"
    """# MRIRecoUI synthetic phantom stack · recipe 1
    # Run from the checkout root with julia --startup-file=no --threads=1 --project=. phantom.jl
    # The bundled direct preset is used when available. Older MRIReco releases use the dictionary API.
    # Julia $VERSION · $versions · CPU · deterministic ComplexF32
    # Full complex result in volume[x, y, slice]. Display changes are excluded.
    $code
    result = $call
    volume = result.volume
    @assert size(volume) == (128, 128, 5)
    $check
    println("Reconstructed ", size(volume), " on CPU")
    """
end

function ViewerResult(volume, versions;lab=nothing)
    size(volume) == PHANTOM_SHAPE || error("Invalid phantom dimensions")
    peak = maximum(abs, volume)
    isfinite(peak) && peak > 0 || error("Invalid phantom signal")
    ViewerResult(volume, peak, versions, julia_recipe(versions;lab))
end

# Each connection selects its own plane. No persistent per-client arrays.
function requested_view(message, run, previous, depth=5, coils=nothing)
    rss_depth = isnothing(coils) ? 0 : get(coils,:depth,1)
    current = previous[2] == run ? previous[3] : (cld(isnothing(coils) ? depth : rss_depth,2), "magnitude")
    startswith(message, "view:$run:") || return current
    parts = split(message, ':')
    length(parts) == 4 && parts[4] in ("magnitude","phase") || return current
    slice = tryparse(Int,parts[3])
    isnothing(slice) && return current
    1 <= slice <= depth && string(slice)==parts[3] || return current
    slice <= rss_depth && parts[4]=="phase" && return current
    (slice, String(parts[4]))
end

# Fixed-range 16-bit big-endian display codes. Reserve phase code 0 for background.
function display_plane(result, (slice, mode), coils=nothing; scale=nothing)
    peak = !isnothing(scale) ? scale : !isnothing(coils) && !hasproperty(coils,:depth) && slice>1+coils.count ? 1f0 : result.peak
    plane = @view result.volume[:,:,slice]
    values = map(plane) do z
        if mode == "phase"
            abs(z) <= peak * 1f-5 ? UInt16(0) :
                round(UInt16, 32768 + 32767 * angle(z) / pi)
        else
            round(UInt16, 65535 * min(1f0,abs(z) / peak))
        end
    end
    bytes2hex(reinterpret(UInt8, vec(hton.(values))))
end

function viewer_snapshot(d, message, previous)
    ready = d.state == :ready
    coils = !isnothing(d.file) && d.file.channels>1 ? (count=d.file.channels,depth=d.file.depth) : d.coils
    view = ready ? requested_view(message, d.id, previous, size(d.result.volume,3), coils) : DEFAULT_VIEW
    fresh = ready && previous[2] != d.id
    changed = ready && (fresh || previous[3] != view)
    # Capture references under the lock. Encoding happens after release.
    info = fresh ? (; d.result.versions, d.result.recipe, shape=size(d.result.volume)) : nothing
    demo = (; d.id, d.state, d.file, d.lab, coils, events=copy(d.events), view, info)
    demo, changed ? d.result : nothing
end
