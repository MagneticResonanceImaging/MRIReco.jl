# Run from the repository root with julia --project=MRIRecoUI MRIRecoUI/bin/serve.jl [port [input_root]]
using MRIRecoUI

function main(args)
    length(args) <= 2 || error("Expected a preferred port and optional MRD and Siemens input directory")
    port = isempty(args) ? 0 : parse(Int, first(args))
    input_root = length(args) == 2 ? args[2] : nothing
    server = serve(; port, input_root)
    try
        wait(server)
    catch err
        err isa InterruptException || rethrow()
    finally
        close(server)
    end
end

Base.exit_on_sigint(false)
main(ARGS)
