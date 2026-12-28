# Execution metadata is evidence only. It never chooses a file or solver.
const PROJECT_VERSION = 3
const PROJECT_ROUTES = ("MRIReco Cartesian FFT / streamed coils","Field-corrected MRIReco operators / Independent solves",
    "Field-corrected MRIReco operators / TE-weighted differences",
    "Field-corrected MRIReco operators / Temporal subspace","Direct","Batch","MRIReco adjoint","MRIReco operators",
    "Direct plan + tuned NFFT","multiCoil plan","multiCoil plan + zero-tolerance adapter",
    "multiCoil plan per echo / Independent solves","multiCoil plan per echo / TE-weighted differences",
    "multiCoilMultiEcho plan / TE-weighted differences","MRIReco operators / Independent solves",
    "MRIReco operators / TE-weighted differences","multiCoilMultiEcho plan / Temporal subspace",
    "multiCoil plan per echo / Temporal subspace","MRIReco operators / Temporal subspace")

function project_runtime(route)
    e=engine_identity()
    (;e.digest,e.api,presets=collect(e.presets),route)
end

function validate_runtime(t)
    project_keys(t,"digest api presets route")
    project_check(t["digest"] isa String && occursin(r"^[0-9a-f]{64}$",t["digest"]) &&
        t["api"] isa Bool && t["route"] in PROJECT_ROUTES &&
        t["presets"] isa AbstractVector && allunique(t["presets"]) &&
        all(in(ENGINE_PRESETS),t["presets"]) && (t["api"] || isempty(t["presets"])))
end

function project_changes(r,e=engine_identity())
    changes=String[]
    recorded=match(r"\d+\.\d+\.\d+",r["engine"]).match
    recorded==e.version || push!(changes,"MRIReco $recorded → $(e.version)")
    r["julia"]==e.julia || push!(changes,"Julia $(r["julia"]) → $(e.julia)")
    if haskey(r,"runtime")
        t=r["runtime"]
        t["digest"]==e.digest || push!(changes,"Engine source $(first(t["digest"],12)) → $(first(e.digest,12))")
        t["api"]==e.api || push!(changes,e.api ? "RecoPlan is now available" : "RecoPlan is no longer available")
        for name in ENGINE_PRESETS
            then=name in t["presets"]
            now=name in e.presets
            then==now || push!(changes,now ? "Added preset $name" : "Unavailable preset $name")
        end
    end
    changes
end

function check_project_engine(r,reviewed)
    changes=project_changes(r)
    isempty(changes) || reviewed || throw(ArgumentError(
        "Review this project in MRIRecoUI before replay. "*join(changes,". ")))
end

# Only validated aliases and extensions reach Julia literals. The JSON, including
# all resolved settings and input digests, stays in a separate private file.
function project_script(document;volume=false)
    r=parse_project(document)
    package=INTEGRATED ? "MRIReco" : "MRIRecoUI"
    filename=volume ? "project.json" : "MRIReco-project.json"
    paths=join((repr(f["alias"]*f["ext"]) for f in r["files"]),", ")
    digest=bytes2hex(SHA.sha256(document))
    """using $package
    import SHA
    # Edit the input paths in alias order. Keep the matching JSON beside this script.
    paths = String[$paths]
    project = joinpath(@__DIR__, "$filename")
    bytes2hex(SHA.sha256(read(project))) == "$digest" || error("Select the matching project JSON.")
    result = $package.replay_project(project, paths; save=false)
    println("Replay complete")
    """
end
