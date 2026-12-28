mutable struct DeviceProbe
    state::Symbol
    names::Vector{String}
    task::Union{Nothing,Task}
    process::Union{Nothing,Base.Process}
end
DeviceProbe() = DeviceProbe(:disabled, String[], nothing, nothing)

function device_report(lines)
    names = [strip(chopprefix(line,"device ")) for line in lines
             if startswith(line,"device ") && 7 < length(line) <= 135]
    !isempty(names) && return (:available, String.(names))
    status = "missing" in lines ? :missing : "unavailable" in lines ? :unavailable : :failed
    status, String[]
end

function start_probe!(s)
    p = s.gpu
    p.state = :checking
    p.task = @async begin
        state, names = :failed, String[]
        try
            dir = normpath(joinpath(@__DIR__,"..","cuda"))
            cmd = worker_command(joinpath(dir,"probe.jl"))
            proc = lock(s.lock) do
                s.stopping && return nothing
                p.process = open(pipeline(cmd; stderr=devnull),"r")
            end
            isnothing(proc) && return
            lines = readlines(proc)
            success(proc) && ((state,names) = device_report(lines))
            close(proc)
        catch
            # An unavailable driver or package never blocks CPU work.
        finally
            lock(s.lock) do
                p.process = nothing
                p.state, p.names = state, names
            end
        end
    end
end
