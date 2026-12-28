using Test,MRIRecoUI

@testset "V11 memory and worker recovery" begin
    U=MRIRecoUI
    x=(;rank=3,bytes=100_000,echoes=1:4)
    grid=(16,16,8)
    host=8prod(grid)*(4+3+4)
    @test !U.volume_headroom(grid,4,x,true;available=host)
    @test U.volume_headroom(grid,4,x,true;available=host+1)
    @test !U.volume_headroom(grid,4,x,false;available=host+1)
    @test U.volume_headroom(grid,4,x,false;available=host+1+x.bytes)

    s=U.serve(open_browser=false,check_cuda=false)
    try
        s.gpu.state=:available
        d=s.demo
        # Interrupt actual child processes before the first CUDA stage completes.
        delays=Float64[]
        for i in 1:6
            U.demo_command!(s,"demo:$(d.id):g3r:out:1024:1")
            @test timedwait(()->!isnothing(d.process),20)==:ok
            id,child,job=d.id,d.process,d.task
            dt=@elapsed begin
                lock(()->U.demo_command!(s,"dismiss:$id"),s.lock)
                wait(job)
                wait(child)
            end
            i>1 && push!(delays,1000dt)
            @test !process_running(child) && d.state==:idle && isnothing(d.process)
            @test !U.publish!(s,id,:ready) && isnothing(d.result)
            @test !("fallback" in d.events)
        end
        @info "V11 cancellation to process exit in ms" delays
        # Simulate allocator failure without exhausting the host. Retry the actual
        # MRIReco CPU worker with the same radial lesson and no altered settings.
        attempts=Vector{String}[]
        function build(worker,args;preset="")
            push!(attempts,copy(args))
            if first(args)=="--cuda"
                code="read(stdin,Int64); println(\"MRIUI cuda\"); flush(stdout); throw(OutOfMemoryError())"
                return `$(Base.julia_cmd()) --startup-file=no -e $code`
            end
            U.worker_command(worker,args;preset)
        end
        f=(;radial3d=true,example=true,dims=(64,64),depth=64,fov=U.Radial3D.FOV,
            mode="out",profiles=1024,channels=1,samples=64,dwell=2.)
        d.file=f
        d.state=:running
        d.id+=1
        U.compute_demo(s,d.id,f;command_builder=build)
        @test length(attempts)==2 && attempts[1][2:end]==attempts[2]
        @test d.state==:ready && isnothing(d.process)
        @test count(==("fallback"),d.events)==1
        @test size(d.result.volume)==(64,64,64) && all(isfinite,d.result.volume)
        @test s.workspace.project.draft.data.device=="CPU fallback"
    finally
        close(s)
    end
end
