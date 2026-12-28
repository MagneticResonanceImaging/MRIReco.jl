# Run separately to simulate a device disappearing after the startup probe.
using Test, MRIRecoUI

@testset "CUDA worker failure" begin
    withenv("CUDA_VISIBLE_DEVICES"=>"-1") do
        server = serve(open_browser=false,check_cuda=false)
        try
            server.gpu.state = :available
            MRIRecoUI.demo_command!(server,"demo:0")
            wait(server.demo.task)
            @test server.demo.state == :ready
            @test count(==("fallback"),server.demo.events) == 1
            @test server.demo.events[1:3] == ["loading","cuda","fallback"]
            @test size(server.demo.result.volume) == MRIRecoUI.PHANTOM_SHAPE
        finally
            close(server)
        end
    end
end
