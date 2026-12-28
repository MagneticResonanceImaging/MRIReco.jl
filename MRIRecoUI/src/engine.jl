# The launcher and every numerical worker resolve the engine independently.
import MRIReco

const ENGINE_PRESETS = ("direct", "standard", "multiCoil", "multiEcho",
                        "multiCoilMultiEcho", "multiCoilMultiEchoSubspace")
const PLAN_API = (:MRIRecoPlan, :RecoPlan, :build, :reconstruct, :setAll!)

function engine_digest(root)
    files = ["Project.toml"]
    for folder in ("src", "ext", "reco_plans")
        base = joinpath(root, folder)
        isdir(base) || continue
        for (dir, _, names) in walkdir(base), name in names
            endswith(name, ".jl") || endswith(name, ".toml") || continue
            push!(files, replace(relpath(joinpath(dir, name), root), '\\'=>'/'))
        end
    end
    buffer = IOBuffer()
    for file in sort!(files)
        write(buffer, file, UInt8(0), SHA.sha256(read(joinpath(root, file))))
    end
    bytes2hex(SHA.sha256(take!(buffer)))
end

# Only disclose the type tree of installed templates. Never serialize parameter
# values, user data, callbacks or paths into a browser snapshot.
function plan_types(m,plan)
    rows=String[]
    function visit(node,depth)
        node isa m.RecoPlan && depth<8 || return
        push!(rows,repeat("  ",depth)*string(nameof(first(typeof(node).parameters))))
        for key in sort!(collect(propertynames(node));by=string)
            child=getproperty(node,key)
            child isa m.RecoPlan && visit(child,depth+1)
        end
    end
    visit(plan,0)
    join(rows,"\n")
end

function identify_engine(m=MRIReco)
    root = pkgdir(m)
    api = all(k -> isdefined(m, k), PLAN_API)
    templates=Dict{String,String}()
    presets = api ? filter(ENGINE_PRESETS) do name
        path = joinpath(root, "reco_plans", name * ".toml")
        isfile(path) || return false
        try
            plan=m.MRIRecoPlan(path)
            templates[name]=plan_types(m,plan)
            true
        catch
            false
        end
    end : ()
    version = string(pkgversion(m))
    digest = engine_digest(root)
    signature = bytes2hex(SHA.sha256(join((VERSION, version, digest, api, presets), "|")))
    (; julia=string(VERSION), version, digest, api, presets, signature, templates)
end

# Freeze the launcher's reference at first use, including across project changes.
const ENGINE_LOCK = ReentrantLock()
const ENGINE_REFERENCE = Ref{Union{Nothing,NamedTuple}}(nothing)
function engine_identity()
    lock(ENGINE_LOCK) do
        isnothing(ENGINE_REFERENCE[]) && (ENGINE_REFERENCE[] = identify_engine())
        ENGINE_REFERENCE[]::NamedTuple
    end
end

function engine_status()
    e = engine_identity()
    (; e.julia, e.version, source=first(e.digest, 12), e.api, e.presets, e.templates,
       launcher=INTEGRATED ? "Integrated" : "Standalone")
end

function verify_engine(expected, preset=""; actual=engine_identity())
    expected == actual.signature ||
        error("MRIReco worker mismatch. Restart the server in the intended Julia project.")
    isempty(preset) || preset in actual.presets ||
        error("This MRIReco installation does not support the requested preset.")
    nothing
end
