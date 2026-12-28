using Test, MRIRecoUI
@testset "M22 abandoned selection and idle cleanup" begin
    U=MRIRecoUI
    s=U.serve(open_browser=false,check_cuda=false,grace_seconds=1.0)
    try
        lock(s.lock) do
            s.disconnected=Inf
            U.workspace_job!(s,`$(Base.julia_cmd()) --startup-file=no -e "sleep(90)"`,identity)
        end
        @test timedwait(()->!isnothing(s.workspace.process),10)==:ok
        proc=s.workspace.process
        @test s.workspace.picking && process_running(proc)
        lock(s.lock) do
            s.disconnected=U.clock()-2
        end
        @test timedwait(()->!isopen(s),5)==:ok
        wait(s)
        @test !process_running(proc)
        @test isnothing(s.workspace.process) && !s.workspace.picking
    finally
        close(s)
    end
end
