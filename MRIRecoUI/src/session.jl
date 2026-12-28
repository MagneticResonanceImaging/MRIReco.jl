# The diagnostic job is independent of guided practice.
function run_check(s, revision)
    for step in 1:100
        sleep(s.duration / 100)
        keep_running = lock(s.lock) do
            if !s.stopping && s.revision == revision && s.phase == :running
                s.progress = step
                step == 100 && (s.phase = :succeeded)
                return step < 100
            end
            false
        end
        keep_running || break
    end
end

function command(s, ws, message)
    lock(s.lock) do
        # A revision is the idempotency key. Replaying an old Run or Cancel
        # after reconnect must never affect a more recent job.
        if !s.stopping && message == "claim" && isnothing(s.controller)
            s.controller = ws
        end
        owner = ws === s.controller
        stop = owner && message == "stop"
        if owner && !s.stopping
            if startswith(message,"compute:")
                compute_command!(s,message)
            elseif startswith(message,"project:")
                project_command!(s,message)
            elseif project_busy(s.workspace.project) && message!="stop"
                nothing
            elseif startswith(message,"pick:")
                workspace_command!(s,message)
            elseif s.workspace.state==:busy && message!="stop"
                nothing
            elseif startswith(message,"dat:") && s.demo.state == :idle && s.mrd.state != :loading
                dat_command!(s,message)
            elseif startswith(message, "mrd:") && s.demo.state == :idle && s.dat.state != :loading
                mrd_command!(s,message)
            elseif (startswith(message,"coils:") || startswith(message,"calibration:") || startswith(message, "demo:") || startswith(message, "dismiss:")) && s.mrd.state != :loading && s.dat.state != :loading
                demo_command!(s, message)
            elseif startswith(message, "guide:") && s.demo.state == :idle
                apply_guide!(s.guide, message)
            elseif message == "run:$(s.revision)" && s.phase != :running
                s.revision += 1
                s.phase = :running
                s.progress = 0
                revision = s.revision
                s.worker = @async run_check(s, revision)
            elseif message == "cancel:$(s.revision)" && s.phase == :running
                s.phase = :cancelled
            elseif message == "release"
                s.controller = nothing
            end
        end
        gpu = (; s.gpu.state, s.gpu.names)
        snapshot = merge(status(s), (; gpu, compute=compute_snapshot(s), project=project_snapshot(s,owner), workspace=workspace_snapshot(s.workspace,s), mrd=mrd_snapshot(s.mrd), dat=mrd_snapshot(s.dat;siemens=true), control=ws === s.controller,
                                      available=isnothing(s.controller), stop))
        snapshot
    end
end

# Snapshot under the session lock. Render immutable data outside the lock.
# Send a Bonito fragment only on first connection or a new guide version.
function reply(s, ws, message, previous)
    model = message
    startswith(message,"model:") && (message="status")
    snapshot, state, version, demo, result, board, request, calibration, tile, sense, view = lock(s.lock) do
        if project_busy(s.workspace.project) && message!="stop"
            message=model="status"
        end
        result = command(s, ws, message)
        demo, plane_source = viewer_snapshot(s.demo, message, previous)
        result, s.guide.state, s.guide.version, demo, plane_source, comparison_request(s,ws,message)..., calibration_request(s,ws,message)...,
            sense_request(s,ws,model)...
    end
    html = previous[1] == version ? nothing : guide_html(state)
    pixels = if !isnothing(result)
        cached_plane(s,demo.id,(:viewer,demo.id,demo.view)) do
            display_plane(result,demo.view,demo.coils)
        end
    end
    cgtile = isnothing(view) ? nothing : (;view.mode,pixels=display_plane(view.image,(1,view.mode)))
    payload = merge(snapshot, (; version, html, board, sense, cgtile, calibration, caltile=calibration_tile(tile), tiles=comparison_tiles(request), demo=merge(demo, (; pixels))))
    HTTP.WebSockets.send(ws, JSON.json(payload))
    delivered = demo.state == :ready ? demo.id : -1
    (version, delivered, demo.view), snapshot.stop
end

function session(s, ws)
    accepted = lock(s.lock) do
        s.stopping && return false
        isempty(s.clients) && (s.controller = ws)
        push!(s.clients, ws)
        s.disconnected = Inf
        true
    end
    accepted || return
    try
        version, _ = reply(s, ws, "status", (-1,-1,DEFAULT_VIEW))
        for msg in ws
            msg isa AbstractString || break
            if ncodeunits(msg)>64
                ws===s.controller && ((ncodeunits(msg)<=FIELD_LIMIT && startswith(msg,"model:")) ||
                    (ncodeunits(msg)<=PROJECT_LIMIT+48 && startswith(msg,"project:")) ||
                    (ncodeunits(msg)<=384 && startswith(msg,"pick:")) ||
                    (ncodeunits(msg)<=4096 && occursin(r"^pick:[0-9]+:echoes:",msg))) || break
            end
            if startswith(msg,"mpr:")
                frame = Multiplanar.request(s,msg)
                HTTP.WebSockets.send(ws,JSON.json((;mpr=frame)))
                continue
            end
            version, stop = reply(s, ws, msg, version)
            if stop
                @async close(s)
                break
            end
        end
    finally
        lock(s.lock) do
            delete!(s.clients, ws)
            ws === s.controller && (s.controller = nothing)
            isempty(s.clients) && (s.disconnected = clock())
        end
    end
end
