# The UI source ships in this same package tree. Its standalone development
# project depends on MRIReco, so never add that project as a dependency here.
export MRIRecoUI

module BrowserBackend end

const _ui_lock = ReentrantLock()
const _ui_backend = Ref{Union{Nothing,Module}}(nothing)

function _ui_module()
    lock(_ui_lock) do
        if isnothing(_ui_backend[])
            _ui_backend[] = Base.include(BrowserBackend, joinpath(pkgdir(@__MODULE__),
                "MRIRecoUI", "src", "MRIRecoUI.jl"))
        end
        _ui_backend[]::Module
    end
end

# Keep handle methods available even if ui() first loads the backend inside
# a function compiled before the browser module was defined.
struct UIServer
    backend::Module
    session::Any
    port::Int
end

Base.show(io::IO, s::UIServer) = print(io, "MRIReco.UIServer(http://127.0.0.1:", s.port, "/)")
Base.wait(s::UIServer) = Base.invokelatest(wait, s.session)
Base.close(s::UIServer) = Base.invokelatest(close, s.session)
Base.isopen(s::UIServer) = Base.invokelatest(isopen, s.session)

"""Return the server address and connection status without the pairing credential."""
ui_status(s::UIServer) = Base.invokelatest(m -> m.status(s.session), s.backend)

"""Generate a private one-time URL for a running browser session."""
pairing_url(s::UIServer) = Base.invokelatest(m -> m.pairing_url(s.session), s.backend)

"""
    MRIReco.ui(; port=8080, open_browser=true, input_root=nothing,
                 grace_seconds=600, check_cuda=true)

Start a local MRIRecoUI server and return a handle. A busy port falls back
to a free loopback port. Use `MRIReco.ui_status(server)` for the address,
`MRIReco.pairing_url(server)` for a private link and `close(server)` to stop.
In a noninteractive Julia script, use `wait(server)` to keep serving.
"""
function ui(; port=8080, open_browser=true, input_root=nothing, grace_seconds=600,
            check_cuda=get(ENV,"MRIRECOUI_CUDA","auto") != "off")
    backend = _ui_module()
    session = Base.invokelatest(backend) do m
        m.serve(; port, open_browser, input_root, grace_seconds, check_cuda)
    end
    UIServer(backend, session, session.port)
end

"""Launch the browser from the Julia REPL. Accepts the same keywords as `MRIReco.ui`."""
MRIRecoUI(; kwargs...) = ui(; kwargs...)

"""Replay a local MRIRecoUI JSON project using paths supplied in input alias order."""
function replay_project(file, paths=String[]; save=false, check_cuda=get(ENV,"MRIRECOUI_CUDA","auto")!="off")
    backend = _ui_module()
    Base.invokelatest(backend) do m
        m.replay_project(file,paths;save,check_cuda)
    end
end
