module MRIRecoUI

import HTTP, JSON, Bonito, SHA
using Random: RandomDevice
using Sockets: @ip_str, listen

export serve, pairing_url, status

const HOST = "127.0.0.1"
const HTTP2 = pkgversion(HTTP).major >= 2
secret() = bytes2hex(rand(RandomDevice(), UInt8, 32))
clock() = time_ns() / 1e9

# Child processes must use the same package layout as the server.
const INTEGRATED = parentmodule(@__MODULE__) !== (@__MODULE__)
include("engine.jl")
include("compute.jl")
include("channel_images.jl")
include("volume_adjoint.jl")
function worker_command(worker, args=String[]; preset="",threads=1)
    engine = engine_identity()
    verify_engine(engine.signature, preset)
    cmd = `$(Base.julia_cmd()) --startup-file=no --threads=$threads --project=$(dirname(Base.active_project())) $worker $args`
    addenv(cmd, "MRIRECOUI_INTEGRATED" => (INTEGRATED ? "1" : "0"),
           "MRIRECOUI_ENGINE" => engine.signature, "MRIRECOUI_PRESET" => preset)
end

include("input_probe.jl")
include("axis_inference.jl")
include("volume3d.jl")
include("radial3d.jl")
include("spiral3d.jl")
volume_job(f)=get(f,:siemens3d,false) || get(f,:radial3d,false) || get(f,:spiral3d,false)
include("multiplanar.jl")
include("guide.jl")
include("views.jl")
include("lab_options.jl")
include("viewer.jl")
include("demo.jl")
include("mrd.jl")
include("device.jl")
include("delta.jl")
include("comparison.jl")
include("calibration.jl")
include("field.jl")
include("echo_maps.jl")
include("temporal_basis.jl")
include("plan_options.jl")
include("sense.jl")
include("derived_dicom.jl")
include("projects.jl")
include("workspace.jl")
include("output.jl")

"""One local server. Use `status`, `close` and `wait` on this handle."""
mutable struct LocalServer
    port::Int
    listener::Any
    lock::ReentrantLock
    done::Base.Event
    stopping::Bool
    ticket::String
    credential::String
    controller::Any
    clients::Set{Any}
    disconnected::Float64
    timer::Union{Nothing,Timer}
    revision::Int
    phase::Symbol
    progress::Int
    worker::Union{Nothing,Task}
    duration::Float64
    guide::GuideSession
    demo::Demo
    mrd::MRDSession
    dat::MRDSession
    gpu::DeviceProbe
    comparison::Comparison
    calibration::CalibrationSession
    sense::SenseSession
    workspace::Workspace
    compute::ComputePolicy
end

url(s) = "http://$HOST:$(s.port)/"
Base.show(io::IO, s::LocalServer) = print(io, "MRIRecoUI.LocalServer(", url(s), ")")
Base.isopen(s::LocalServer) = lock(() -> !s.stopping, s.lock)
Base.wait(s::LocalServer) = wait(s.done)

"""Return a private, single-use browser link. Invalidates any unused earlier link."""
function pairing_url(s::LocalServer)
    lock(s.lock) do
        s.stopping && error("Server stopped")
        s.ticket = secret()
        url(s) * "#" * s.ticket
    end
end

"""Return the server address and a snapshot without browser credentials."""
function status(s::LocalServer)
    lock(s.lock) do
        (; url=url(s), engine=engine_status(), connected=length(s.clients), revision=s.revision,
           state=s.stopping ? :stopped : s.phase, progress=s.progress)
    end
end

function Base.close(s::LocalServer)
    first = lock(s.lock) do
        s.stopping && return false
        s.stopping = true
        invalidate!(s.demo)
        clear_comparison!(s.comparison)
        reset_sense!(s.sense)
        reset_calibration!(s.calibration)
        stop_mrd!(s.mrd)
        stop_mrd!(s.dat)
        w = s.workspace
        !isnothing(w.process) && process_running(w.process) && kill(w.process)
        if !isnothing(s.gpu.process) && process_running(s.gpu.process)
            kill(s.gpu.process)
        end
        s.ticket = s.credential = ""
        s.controller = nothing
        empty!(s.clients)
        isnothing(s.timer) || close(s.timer)
        true
    end
    first || return wait(s)
    try
        HTTP.forceclose(s.listener)
        isnothing(s.worker) || wait(s.worker)
        isnothing(s.demo.task) || wait(s.demo.task)
        isnothing(s.mrd.task) || wait(s.mrd.task)
        isnothing(s.dat.task) || wait(s.dat.task)
        isnothing(s.gpu.task) || wait(s.gpu.task)
        isnothing(s.calibration.task) || wait(s.calibration.task)
        isnothing(s.sense.task) || wait(s.sense.task)
        isnothing(s.workspace.task) || wait(s.workspace.task)
        isnothing(s.workspace.project.task) || wait(s.workspace.project.task)
        foreach(wait,s.workspace.writers)
        remove_stage!(s.workspace)
    finally
        notify(s.done)
    end
    nothing
end

include("session.jl")
include("transport.jl")

function open_default_browser(link)
    if Sys.iswindows()
        # ShellExecute opens the URL with the registered browser, without a shell.
        result = ccall((:ShellExecuteW, "shell32"), Ptr{Cvoid},
                       (Ptr{Cvoid}, Cwstring, Cwstring, Ptr{Cvoid}, Ptr{Cvoid}, Cint),
                       C_NULL, "open", link, C_NULL, C_NULL, 1)
        return UInt(result) > 32
    end
    cmd = Sys.isapple() ? `open $link` : `xdg-open $link`
    success(pipeline(cmd; stdout=devnull, stderr=devnull))
end

"""
    serve(; port=0, open_browser=true, grace_seconds=600, input_root=nothing, check_cuda=true)

Start a loopback-only browser session. A busy preferred port falls back to a
free port. Keep Julia running. Use `pairing_url(server)` for a private manual
link, `status(server)` for diagnostics and `close(server)` to stop. Choose files
with the local system picker or provide an initial input_root.
"""
serve(; port=0, open_browser=true, grace_seconds=600, input_root=nothing,
      check_cuda=get(ENV,"MRIRECOUI_CUDA","auto") != "off") =
    launch(port, open_browser, grace_seconds, open_default_browser; input_root, check_cuda)

function launch(port, open_browser::Bool, grace, opener; duration=12.0, input_root=nothing, check_cuda=false)
    port isa Integer && !(port isa Bool) && 0 <= port <= 65535 ||
        throw(ArgumentError("Port must be an integer from 0 to 65535"))
    isfinite(grace) && grace > 0 || throw(ArgumentError("Grace period must be positive"))
    engine_identity()
    s = LocalServer(0, nothing, ReentrantLock(), Base.Event(), false, "", secret(),
                    nothing, Set{Any}(), Inf, nothing, 0, :idle, 0, nothing, duration, GuideSession(), Demo(),
                    MRDSession(input_root), MRDSession(input_root), DeviceProbe(), Comparison(), CalibrationSession(), SenseSession(), Workspace(), ComputePolicy())
    s.listener = bind_local(stream -> handle_stream(s, stream), Int(port))
    try
        s.port = HTTP.port(s.listener)
        ready = HTTP.get(url(s) * "health"; retry=false, proxy=nothing)
        String(ready.body) == "MRIRecoUI ready" || error("Readiness check failed")
        s.timer = Timer(min(1.0, grace); interval=min(1.0, grace)) do _
            expired = lock(s.lock) do
                if isempty(s.clients) && !s.workspace.picking && !compute_idle(s)
                    s.disconnected=clock()
                end
                isempty(s.clients) && clock() - s.disconnected >= grace
            end
            expired && close(s)
        end
        if port != 0 && port != s.port
            println("Port $port is busy. Selected $(s.port) instead.")
        end
        println("MRIRecoUI listening at ", url(s))
        check_cuda && start_probe!(s)
        opened = open_browser && try
            opener(pairing_url(s)) === true
        catch
            false
        end
        if !opened
            println("For a one-time link, run $(INTEGRATED ? "MRIReco." : "")pairing_url(server) in Julia.")
        end
        s
    catch
        close(s)
        rethrow()
    end
end

end
