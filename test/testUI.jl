using Test, MRIReco

@testset "Integrated browser launcher" begin
    before = (Base.active_project(), copy(LOAD_PATH))
    for port in (-1, true, 65536)
        @test_throws ArgumentError MRIReco.ui(; port, open_browser=false, check_cuda=false)
    end
    function first_run()
        s = MRIRecoUI(port=0, open_browser=false, check_cuda=false)
        try
            @test isopen(s)
            @test MRIReco.ui_status(s).url == "http://127.0.0.1:$(s.port)/"
            @test !occursin("#", sprint(show, s))
            @test MRIReco.pairing_url(s) != MRIReco.pairing_url(s)
            t = MRIReco.ui(port=s.port, open_browser=false, check_cuda=false)
            try
                @test t.port != s.port
                @test t.backend === s.backend
                @test isopen(s)
            finally
                close(t)
                wait(t)
            end
            Base.invokelatest(s.backend) do U
                @test s.session.gpu.state == :disabled
                home = U.HTTP.get(MRIReco.ui_status(s).url; proxy=nothing)
                @test occursin("Select file", String(home.body))
                U.demo_command!(s.session, "demo:0")
                wait(s.session.demo.task)
                @test s.session.demo.state == :ready
                @test size(s.session.demo.result.volume) == (128,128,5)
                @test maximum(abs,s.session.demo.result.volume) > 0
            end
        finally
            close(s)
            wait(s)
        end
        @test !isopen(s)
        @test_throws ErrorException MRIReco.pairing_url(s)
    end
    first_run()
    @test before == (Base.active_project(), LOAD_PATH)
    if VERSION >= v"1.12"
        @test MRIReco.CLI.options(String[]).port == 8080
        @test !MRIReco.CLI.options(["--no-browser"]).open_browser
        @test MRIReco.CLI.options(["--port","0"]).port == 0
        @test_throws ArgumentError MRIReco.CLI.options(["--port","65536"])
        @test_throws ArgumentError MRIReco.CLI.options(["--other"])
    end
end
