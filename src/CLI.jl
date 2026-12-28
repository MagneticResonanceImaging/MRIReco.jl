module CLI
import ..MRIReco

function options(args)
    port = 8080
    browser = true
    root = nothing
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--no-browser"
            browser = false
        elseif arg in ("--port", "--input-root")
            i += 1
            i <= length(args) || throw(ArgumentError("Missing value for $arg"))
            if arg == "--port"
                port = tryparse(Int, args[i])
                !isnothing(port) && 0 <= port <= 65535 ||
                    throw(ArgumentError("Choose a port between 0 and 65535"))
            else
                root = abspath(args[i])
                isdir(root) || throw(ArgumentError("Select an existing input folder"))
            end
        else
            throw(ArgumentError("Unknown option. Run mrireco --help for usage."))
        end
        i += 1
    end
    (; port, open_browser=browser, input_root=root)
end

function (@main)(args)
    if any(arg -> arg in ("-h", "--help"), args)
        println("Usage: mrireco [--port 8080] [--input-root DIRECTORY] [--no-browser]")
        println("Start the local MRIReco browser. Press Ctrl+C to stop.")
        return 0
    end
    config = try
        options(args)
    catch err
        err isa ArgumentError || rethrow()
        println(stderr, err.msg)
        return 2
    end
    Base.exit_on_sigint(false)
    server = MRIReco.ui(; config...)
    try
        if !config.open_browser && stdout isa Base.TTY
            println("Private one-time link (do not share): ", MRIReco.pairing_url(server))
        end
        wait(server)
    catch err
        err isa InterruptException || rethrow()
    finally
        close(server)
    end
    return 0
end

end
