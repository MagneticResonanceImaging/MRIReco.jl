function busy_port(err)
    HTTP2 && err isa HTTP.AddressInUseError && return true
    err isa Base.IOError && return err.code == Base.UV_EADDRINUSE
    err isa Base.SystemError && return err.errnum == Base.Libc.EADDRINUSE
    hasproperty(err, :err) && return busy_port(err.err)
    false
end

function bind_local(handler, port)
    try
        if HTTP2
            return HTTP.listen!(handler, HOST, port; reuseaddr=false, allow_h2c=false,
                                max_header_bytes=16384, read_header_timeout=10)
        end
        # HTTP 1.x needs an already bound socket to report an ephemeral port.
        socket = listen(ip"127.0.0.1", port)
        try
            return HTTP.listen!(handler, socket; verbose=false, readtimeout=30)
        catch
            close(socket)
            rethrow()
        end
    catch err
        port != 0 && busy_port(err) || rethrow()
        return bind_local(handler, 0)
    end
end

const HEADERS = [
    "Cache-Control" => "no-store",
    "Referrer-Policy" => "no-referrer",
    "X-Content-Type-Options" => "nosniff",
    "Content-Security-Policy" => "default-src 'none'; script-src 'self'; style-src 'self'; connect-src 'self' ws://127.0.0.1:*; frame-ancestors 'none'; base-uri 'none'; form-action 'none'"
]

function respond(stream, code, text, mime="text/plain")
    HTTP.setstatus(stream, code)
    for header in HEADERS
        HTTP.setheader(stream, header)
    end
    HTTP.setheader(stream, "Content-Type" => "$mime; charset=utf-8")
    HTTP.setheader(stream, "Content-Length" => string(sizeof(text)))
    HTTP.startwrite(stream)
    write(stream, text)
    nothing
end

function handle_stream(s, stream)
    req = stream.message
    header(name) = HTTP.header(req, name, "")
    origin = "http://$HOST:$(s.port)"
    deny() = respond(stream, 403, "Access denied")
    # All M01 requests are bodyless. Never buffer an uploaded file.
    if header("Content-Length") ∉ ("", "0") || !isempty(header("Transfer-Encoding"))
        respond(stream, 413, "Request body not supported")
        # HTTP 1.x requires a drained request before it closes the read side.
        if !HTTP2
            while !eof(stream)
                readavailable(stream)
            end
        end
        return
    end
    header("Host") == "$HOST:$(s.port)" || return deny()
    header("Origin") in ("", origin) || return deny()
    isopen(s) || return respond(stream, 503, "Stopping")
    if HTTP.WebSockets.isupgrade(req)
        req.target == "/session" && header("Origin") == origin || return deny()
        # Authenticate before the upgrade. Only the public protocol name is echoed.
        offered = strip.(split(header("Sec-WebSocket-Protocol"), ','))
        valid = lock(s.lock) do
            !s.stopping && offered == ["mrireco", "s." * s.credential]
        end
        valid || return deny()
        if HTTP2
            return HTTP.WebSockets.upgrade(ws -> session(s, ws), stream;
                subprotocols=["mrireco"], maxframesize=FIELD_LIMIT, maxfragmentation=128)
        end
        HTTP.setheader(stream, "Sec-WebSocket-Protocol" => "mrireco")
        return HTTP.WebSockets.upgrade(ws -> session(s, ws), stream;
            maxframesize=FIELD_LIMIT, maxfragmentation=128, suppress_close_error=true)
    end
    if req.method == "POST" && req.target == "/pair"
        header("Origin") == origin || return deny()
        key = lock(s.lock) do
            isempty(s.ticket) && return nothing
            header("Authorization") == "Bearer " * s.ticket || return nothing
            s.ticket = ""
            s.credential
        end
        isnothing(key) && return deny()
        return respond(stream, 200, key)
    end
    if req.method=="POST" && startswith(req.target,"/dicom/")
        header("Origin")==origin || return deny()
        item=lock(s.lock) do
            !isempty(s.credential) && header("Authorization")=="Bearer "*s.credential || return nothing
            i=findfirst(d->req.target=="/dicom/"*d.label,s.workspace.downloads)
            isnothing(i) ? nothing : s.workspace.downloads[i]
        end
        isnothing(item) && return deny()
        root=dirname(item.path)
        checked_stamp(root,item.path)==item.sig || return respond(stream,410,"Output changed")
        return open(item.path,"r") do io
            stamp(stat(io))==item.sig || return respond(stream,410,"Output changed")
            HTTP.setstatus(stream,200)
            for h in HEADERS
                HTTP.setheader(stream,h)
            end
            HTTP.setheader(stream,"Content-Type"=>(item.kind=="zip" ? "application/zip" : "application/dicom"))
            HTTP.setheader(stream,"Content-Disposition"=>"attachment; filename=MRIReco-"*item.method*"."*item.kind)
            HTTP.setheader(stream,"Content-Length"=>string(item.sig.size))
            HTTP.startwrite(stream)
            while !eof(io)
                write(stream,read(io,65536))
            end
        end
    end
    req.method == "GET" || return respond(stream, 405, "Method not allowed")
    req.target == "/health" && return respond(stream, 200, "MRIRecoUI ready")
    for (route, file, mime) in (("/", "index.html", "text/html"),
                                ("/field.js", "field.js", "text/javascript"),
                                ("/sense.js", "sense.js", "text/javascript"),
                                ("/calibration.js", "calibration.js", "text/javascript"),
                                ("/compare.js", "compare.js", "text/javascript"),
                                ("/projects.js", "projects.js", "text/javascript"),
                                ("/multiplanar.js", "multiplanar.js", "text/javascript"),
                                ("/axis-inference.js", "axis-inference.js", "text/javascript"),
                                ("/workspace.js", "workspace.js", "text/javascript"),
                                ("/session.js", "session.js", "text/javascript"),
                                ("/session.css", "session.css", "text/css"))
        if req.target == route
            return respond(stream, 200, read(joinpath(@__DIR__, "..", "assets", file), String), mime)
        end
    end
    respond(stream, 404, "Not found")
end
