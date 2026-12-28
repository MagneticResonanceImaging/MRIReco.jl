@testset "MRIRecoUI M04" begin
    result = MRIRecoUI.Phantom.reconstruct_stack()
    @test size(result.volume) == (128,128,5)
    @test maximum(abs,result.volume-result.source) < 2e-6
    @test result.volume[:,:,1] != result.volume[:,:,5]
    original = copy(result.volume)
    view = MRIRecoUI.ViewerResult(result.volume, "MRIReco 0.9.2")
    @test !occursin("include(",view.recipe)
    @test !occursin(pwd(),view.recipe)
    @test occursin("MRIReco.reconstruction(",view.recipe)
    @test_throws ErrorException MRIRecoUI.ViewerResult(zeros(ComplexF32,128,128,5),"")
    @test_throws ErrorException MRIRecoUI.ViewerResult(ones(ComplexF32,128,128,1),"")
    codes(key) = ntoh.(reinterpret(UInt16,hex2bytes(MRIRecoUI.display_plane(view,key))))
    phase = codes((3,"phase"))
    mag = codes((3,"magnitude"))
    @test length(phase) == length(mag) == 128^2
    @test phase[1] == mag[1] == 0
    @test mag[16*128+22] >= 65534
    @test isapprox((Int(phase[16*128+22])-32768)*pi/32767,
                   angle(result.source[22,17,3]); atol=0.00005)
    @test codes((1,"phase")) != codes((5,"phase"))
    s = serve(open_browser=false)
    try
        lock(s.lock) do
            s.demo.id = 7
            s.demo.state = :ready
            s.demo.result = view
        end
        key = String(pair(s,pairing_url(s)).body)
        connect_session(s,key) do ws
            initial = readstate(ws)["demo"]
            @test initial["view"] == [3,"magnitude"]
            @test initial["info"]["recipe"] == view.recipe
            @test length(initial["pixels"]) == 128^2*4
            @test isnothing(action(ws,"status")["demo"]["pixels"])
            selected = action(ws,"view:7:4:phase")["demo"]
            @test selected["view"] == [4,"phase"]
            @test selected["pixels"] == MRIRecoUI.display_plane(view,(4,"phase"))
            @test isnothing(selected["info"])
            for bad in ("view:6:1:phase","view:7:0:phase","view:7:6:phase","view:7:3:other",
                        "view:7:2:phase:extra","view:7:04:magnitude")
                reply = action(ws,bad)["demo"]
                @test reply["view"] == [4,"phase"] && isnothing(reply["pixels"])
            end
            connect_session(s,key) do second
                @test readstate(second)["demo"]["view"] == [3,"magnitude"]
                @test action(second,"view:7:1:phase")["demo"]["view"] == [1,"phase"]
                @test action(ws,"status")["demo"]["view"] == [4,"phase"]
            end
            @test action(ws,"status")["demo"]["id"] == 7
            @test isnothing(s.demo.task)
            @test view.volume == original
            @test action(ws,"dismiss:7")["demo"]["state"] == "idle"
            @test isnothing(s.demo.result)
        end
    finally
        close(s)
    end
end
