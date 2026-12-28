using Test
mode = only(ARGS)
if mode == "integrated"
    import MRIReco
    server = MRIReco.ui(; port=0, open_browser=false, check_cuda=false)
    const U = server.backend
else
    import MRIRecoUI
    const U = MRIRecoUI
    server = U.serve(; port=0, open_browser=false, check_cuda=false)
end

try
    @testset "R00 $mode" begin
        state = U.status(mode == "integrated" ? server.session : server)
        e = U.engine_identity()
        @test state.engine == U.engine_status()
        @test U.INTEGRATED == (mode == "integrated")
        @test e.api == (mode != "released")
        @test e.presets == (mode == "released" ? () : U.ENGINE_PRESETS)
        @test (realpath(pkgdir(U.MRIReco)) == realpath(joinpath(@__DIR__, "../.."))) == (mode != "released")
        worker = joinpath(@__DIR__, "engine_worker.jl")
        if mode == "released"
            @test_throws ErrorException U.worker_command(worker; preset="direct")
        end
        for layout in ("cpu", "overlay")
            if layout == "overlay" && get(ENV,"MRIUI_TEST_OVERLAY","0") != "1"
                @test_skip layout == "overlay"
                continue
            end
            cmd = U.worker_command(worker, [layout]; preset=e.api ? "direct" : "")
            @test strip(read(cmd, String)) == e.signature
            if layout == "cpu"
                bad = addenv(cmd, "MRIRECOUI_ENGINE" => repeat("0",64))
                @test !success(pipeline(bad; stdout=devnull, stderr=devnull))
            end
        end
        println(state.engine)
    end
finally
    close(server)
    wait(server)
end
