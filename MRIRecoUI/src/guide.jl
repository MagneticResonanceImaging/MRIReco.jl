# All values are teaching labels. No files, arrays, plans or jobs are created.
const STEPS = ("Source", "Prepare", "Reconstruct", "Compare", "Export")
const SOURCES = (
    (; name="Cartesian", grid="128 × 128", channels=4, sampling="Parallel lines"),
    (; name="Radial", grid="128 × 128", channels=8, sampling="Radial spokes"),
)
const METHODS = (
    (; name="RSS", full="Root sum of squares", need="Multiple channels",
        reason="Combines the signal from each coil into a magnitude image."),
    (; name="CG-SENSE", full="Parallel imaging", need="Coil sensitivity maps",
        reason="Uses a map of each coil’s sensitivity to separate overlapping signals."),
    (; name="CS-TV", full="Compressed sensing", need="Maps and regularization settings",
        reason="Favors smoother regions. Strong smoothing can hide fine detail."),
)

Base.@kwdef struct Guide
    step::Int = 1
    reached::Int = 1
    source::Int = 1
    method::Int = 1
    repaired::Bool = false
    issue::Symbol = :none
    finished::Bool = false
end

function change(g; step=g.step, reached=g.reached, source=g.source, method=g.method,
                repaired=g.repaired, issue=:none, finished=g.finished)
    Guide(; step, reached, source, method, repaired, issue, finished)
end

# Resolve actions against the current state. Never evaluate browser-supplied text.
function transition(g::Guide, action)
    action == "reset" && return Guide()
    action == "back" && return change(g; step=max(1,g.step-1))
    for i in eachindex(STEPS)
        if action == "step$i"
            i <= g.reached || return change(g; issue=:locked)
            return change(g; step=i)
        end
    end
    if g.step == 1
        for i in eachindex(SOURCES)
            action == "source$i" && return i == g.source ? g : Guide(source=i)
        end
    elseif g.step == 2 && action == "repair" && g.issue == :nodes
        return change(g; repaired=true)
    elseif g.step == 3
        for i in eachindex(METHODS)
            if action == "method$i"
                return i == g.method ? g : change(g; method=i, reached=3, finished=false)
            end
        end
    end
    if action == "next"
        g.step == 2 && g.source == 2 && !g.repaired && return change(g; issue=:nodes)
        g.step == length(STEPS) && return change(g; finished=true)
        return change(g; step=g.step+1, reached=max(g.reached,g.step+1))
    end
    g
end

mutable struct GuideSession
    state::Guide
    version::Int
end
GuideSession() = GuideSession(Guide(), 0)

function apply_guide!(guide, message)
    parts = split(message, ':'; limit=3)
    length(parts) == 3 && parts[1] == "guide" && parts[2] == string(guide.version) || return
    next = transition(guide.state, parts[3])
    if next != guide.state
        guide.state = next
        guide.version += 1
    end
end
