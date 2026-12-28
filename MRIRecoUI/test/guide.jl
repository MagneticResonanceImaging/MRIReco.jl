using MRIRecoUI: Guide, GuideSession, transition, apply_guide!, guide_html, TITLES

@testset "MRIRecoUI M02" begin
    @testset "Guided practice" begin
        start = Guide()
        @test transition(start, "step5").issue == :locked
        @test transition(start, "back") == start
        @test transition(start, "method2") == start
        @test transition(start, "repair") == start
        for method in 1:3
            g = start
            for step in 1:5
                step == 3 && (g = transition(g, "method$method"))
                @test g.step == g.reached == step
                @test occursin(TITLES[step], guide_html(g))
                g = transition(g, "next")
            end
            @test g.finished && g.method == method
            @test transition(g, "next") == g
            @test transition(g, "back").step == 4
            edited = transition(transition(g,"step3"), "method$(mod1(method+1,3))")
            @test edited.reached == 3 && !edited.finished
            @test transition(edited, "step4").issue == :locked
            @test transition(transition(g,"step1"), "source2") == Guide(source=2)
        end
        radial = transition(start,"source2")
        check = transition(radial,"next")
        @test transition(check,"source1") == check
        @test transition(check,"repair") == check
        failed = transition(check,"next")
        @test failed.step == failed.reached == 2 && failed.issue == :nodes
        @test occursin("Sample positions are missing", guide_html(failed))
        @test transition(failed,"next") == failed
        fixed = transition(failed,"repair")
        @test fixed.repaired && fixed.issue == :none
        @test transition(fixed,"next").step == 3
        @test transition(fixed,"reset") == start
    end
    @testset "Command validation" begin
        g = GuideSession()
        for msg in ("guide", "guide:1:next", "guide:00:next", "guide:0:next:x",
                    "guide:0:<script>", "guide:0:source0", "guide:0:method3", "other:0:next")
            apply_guide!(g,msg)
            @test g.version == 0 && g.state == Guide()
        end
        apply_guide!(g,"guide:0:next")
        apply_guide!(g,"guide:0:next")
        @test g.version == 1 && g.state.step == 2
        apply_guide!(g,"guide:1:reset")
        apply_guide!(g,"guide:0:next")
        @test g.version == 2 && g.state == Guide()
    end
    @testset "Paired views, refresh and idle diagnostics" begin
        s = serve(open_browser=false)
        try
            key = String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                @test occursin(TITLES[1], readstate(ws)["html"])
                @test isnothing(action(ws,"status")["html"])
                @test occursin(TITLES[2], action(ws,"guide:0:next")["html"])
                @test isnothing(action(ws,"guide:0:next")["html"])
                connect_session(s,key) do viewer
                    @test readstate(viewer)["version"] == 1
                    @test action(viewer,"guide:1:reset")["version"] == 1
                    @test action(ws,"guide:1:next")["version"] == 2
                    @test occursin(TITLES[3], action(viewer,"status")["html"])
                end
            end
            @test timedwait(() -> status(s).connected == 0, 3) == :ok
            connect_session(s,key) do ws
                data = readstate(ws)
                @test occursin(TITLES[3], data["html"])
                @test data["revision"] == 0 && data["state"] == "idle"
            end
        finally
            close(s)
        end
    end
end
