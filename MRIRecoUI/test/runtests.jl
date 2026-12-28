using Test, MRIRecoUI, Sockets
ENV["MRIRECOUI_CUDA"] = "off"
import HTTP, JSON
include("engine.jl")

function request(s, path; method="GET", headers=Pair{String,String}[])
    HTTP.request(method, status(s).url * path, headers; retry=false,
                 proxy=nothing, status_exception=false)
end

origin(s) = rstrip(status(s).url, '/')
function pair(s, link; from=origin(s))
    token = last(split(link, '#'))
    request(s, "pair"; method="POST", headers=["Origin"=>from, "Authorization"=>"Bearer $token"])
end

function connect_session(f, s, credential)
    path = replace(status(s).url, "http:"=>"ws:") * "session"
    headers = ["Origin"=>String(origin(s))]
    protocols = ["mrireco", "s." * credential]
    if MRIRecoUI.HTTP2
        HTTP.WebSockets.open(f, path; headers, subprotocols=protocols)
    else
        push!(headers, "Sec-WebSocket-Protocol"=>join(protocols, ", "))
        HTTP.WebSockets.open(f, path; headers, retry=false, proxy=nothing)
    end
end

function readstate(ws)
    JSON.parse(String(HTTP.WebSockets.receive(ws)))
end

function action(ws, command)
    HTTP.WebSockets.send(ws, command)
    readstate(ws)
end

@testset "MRIRecoUI M01" begin
    @testset "Lifecycle and automatic fallback" begin
        for port in (-1, 65536, 1.5, true)
            @test_throws ArgumentError serve(; port, open_browser=false)
        end
        @test_throws ArgumentError serve(open_browser=false, grace_seconds=0)
        held = listen(ip"127.0.0.1", 0)
        busy = Int(last(getsockname(held)))
        links = String[]
        function opener(link)
            @test String(HTTP.get(first(split(link, '#')) * "health"; proxy=nothing).body) == "MRIRecoUI ready"
            push!(links, link)
            false
        end
        try
            s = MRIRecoUI.launch(busy, true, 600, opener)
            try
                @test isopen(s) && s.port > 0 && s.port != busy
                @test length(links) == 1
                @test startswith(only(links), status(s).url * "#")
                @test !occursin('#', sprint(show,s))
                @test request(s, "").status == 200
                @test request(s, "session.js").status == 200
                @test request(s, "session.css").status == 200
                @test request(s, "Project.toml").status == 404
                @test request(s, "health"; headers=["Host"=>"foreign.invalid"]).status == 403
                @test request(s, ""; headers=["Origin"=>"https://foreign.invalid"]).status == 403
                @test pair(s, only(links); from="https://foreign.invalid").status == 403
                @test pair(s, only(links)).status == 200
                @test pair(s, only(links)).status == 403
                peer = connect(ip"127.0.0.1", busy)
                close(accept(held))
                close(peer)
                @test isopen(held)
            finally
                close(s)
            end
            wait(s)
            @test !isopen(s)
            close(s)
            @test_throws ErrorException pairing_url(s)
            next = serve(port=s.port, open_browser=false)
            try
                @test next.port == s.port
            finally
                close(next)
            end
        finally
            close(held)
        end
    end

    @testset "Independent instances and manual recovery" begin
        @test_throws ArgumentError serve(open_browser=false, grace_seconds=0)
        a = serve(open_browser=false)
        try
            b = MRIRecoUI.launch(a.port, true, 600, _ -> error("No browser installed"))
            try
                @test a.port != b.port
                link = pairing_url(b)
                @test pair(a,link).status == 403
                @test pair(b,link).status == 200
                @test request(b, "pair"; method="POST").status == 403
                @test request(b, "session.js"; method="POST").status == 405
                @test HTTP.post(status(b).url * "pair", ["Origin"=>String(origin(b))],
                                "body"; proxy=nothing, status_exception=false).status == 413
            finally
                close(b)
            end
            @test request(a, "health").status == 200
        finally
            close(a)
        end
    end

    @testset "Pairing and WebSocket boundaries" begin
        s = serve(open_browser=false)
        try
            stale = pairing_url(s)
            current = pairing_url(s)
            @test pair(s, stale).status == 403
            response = pair(s, current)
            @test response.status == 200
            @test HTTP.header(response, "Cache-Control") == "no-store"
            key = String(response.body)
            for (site, token) in [("https://foreign.invalid", key), (origin(s),"invalid"), ("", key)]
                headers = ["Connection"=>"Upgrade", "Upgrade"=>"websocket",
                           "Sec-WebSocket-Version"=>"13", "Sec-WebSocket-Key"=>"dGhlIHNhbXBsZSBub25jZQ==",
                           "Origin"=>String(site), "Sec-WebSocket-Protocol"=>"mrireco, s.$token"]
                # Use a fresh connection for each rejected upgrade. HTTP 1.x
                # clients can reuse a socket closed by a previous handshake.
                socket = connect(ip"127.0.0.1", s.port)
                try
                    write(socket, "GET /session HTTP/1.1\r\nHost: 127.0.0.1:$(s.port)\r\n")
                    for (name, value) in headers
                        isempty(value) || write(socket, "$name: $value\r\n")
                    end
                    write(socket, "\r\n")
                    @test startswith(readline(socket), "HTTP/1.1 403")
                    readuntil(socket, "\r\n\r\n")
                    @test String(read(socket, sizeof("Access denied"))) == "Access denied"
                finally
                    close(socket)
                end
            end
            @test status(s).connected == 0
        finally
            close(s)
        end
    end

    @testset "Refresh, ownership, cancellation and completion" begin
        s = MRIRecoUI.launch(0, false, 600, identity; duration=2.0)
        try
            key = String(pair(s, pairing_url(s)).body)
            connect_session(s,key) do ws
                @test readstate(ws)["control"]
                @test action(ws,"run:0")["state"] == "running"
                @test action(ws,"run:0")["revision"] == 1
                @test request(s,"health").status == 200
                @test action(ws,"status")["state"] == "running"
            end
            @test timedwait(() -> status(s).connected == 0, 3) == :ok
            connect_session(s,key) do ws
                @test readstate(ws)["revision"] == 1
                @test action(ws,"cancel:1")["state"] == "cancelled"
                @test action(ws,"run:0")["state"] == "cancelled"
                connect_session(s,key) do second
                    @test !readstate(second)["control"]
                    @test action(second,"run:1")["revision"] == 1
                    @test !action(second,"stop")["stop"]
                    @test action(ws,"release")["available"]
                    @test action(second,"claim")["control"]
                    @test action(second,"run:1")["revision"] == 2
                    @test action(second,"cancel:1")["state"] == "running"
                    @test timedwait(() -> status(s).state == :succeeded, 5) == :ok
                    @test action(second,"status")["progress"] == 100
                end
            end
        finally
            close(s)
        end
    end

    @testset "Disconnect timeout" begin
        s = serve(open_browser=false, grace_seconds=0.3)
        try
            connect_session(s,String(pair(s,pairing_url(s)).body)) do ws
                readstate(ws)
                @test action(ws, "run:0")["state"] == "running"
            end
            @test timedwait(() -> !isopen(s), 4) == :ok
        finally
            close(s)
        end
    end
end
include("guide.jl")
include("demo.jl")
include("contract.jl")
include("direct_plan.jl")
include("viewer.jl")
include("mrd.jl")
include("profiles.jl")
include("file_plane.jl")
include("coils.jl")
include("multichannel.jl")
include("siemens.jl")
include("twix_reader.jl")
include("conversion.jl")
include("sampling.jl")
include("radial.jl")
include("comparison.jl")
include("calibration.jl")
include("sense.jl")
include("coil_parity.jl")
include("tv.jl")
include("iterative_plan.jl")
include("advanced_plans.jl")
include("plan_options.jl")
include("field.jl")
include("field_parity.jl")
include("workspace.jl")
include("trajectory_arrays.jl")
include("trajectory_parity.jl")
include("echo_series.jl")
include("echo_maps.jl")
include("echo_registration.jl")
include("dicom.jl")
include("spatial.jl")
include("kspace.jl")

include("projects.jl")
include("project_runtime.jl")
include("project_fields.jl")

include("sampling_lab.jl")

include("volume3d.jl")
include("volume_cpu.jl")

include("multiplanar.jl")
include("compute.jl")
include("recovery.jl")

include("input_probe.jl")
include("axis_inference.jl")
include("volume_import.jl")
include("radial3d.jl")
include("channel_images.jl")
include("spiral3d.jl")
include("siemens_volume.jl")
include("volume_solver.jl")
include("streamed.jl")
include("volume_controls.jl")
include("volume_echo.jl")
include("volume_projects.jl")
include("volume_project_sources.jl")
include("volume_export_gates.jl")
include("volume_resilience.jl")
include("volume_compatibility.jl")
