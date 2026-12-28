using Test
isdefined(Main,:MRIRecoUI) || include("../src/worker_bootstrap.jl")

@testset "M21 policy, authorization, memory and bounded LRU" begin
    U=MRIRecoUI
    s=U.serve(open_browser=false,check_cuda=false)
    d=s.demo
    p=s.compute
    c=d.cache
    try
        s.controller=:owner
        s.gpu.state=:available
        @test U.prefer_cuda(s)
        @test U.compute_limit(p,128U.MIB)==0
        @test U.compute_limit(p,512U.MIB)==256U.MIB
        U.command(s,:observer,"compute:0:cpu:1:256:4")
        for bad in ("cpu:0:256:4","cpu:9:256:4","cpu:x:256:4","cpu:1:100:4","cpu:1:256:128","gpu:1:256:4")
            U.command(s,:owner,"compute:0:"*bad)
        end
        @test p.revision==0
        d.state=:running
        U.command(s,:owner,"compute:0:cpu:1:256:4")
        @test p.revision==0
        d.state=:idle
        threads=min(2,U.WORKER_THREADS)
        U.command(s,:owner,"compute:0:cpu:$threads:256:4")
        U.command(s,:owner,"compute:0:auto:1:0:0")
        @test p.revision==1 && !U.prefer_cuda(s) && p.threads==threads
        @test U.compute_limit(p,1024U.MIB)==256U.MIB
        @test c.limit==4U.MIB
        d.state=:running
        large=(;dims=(512,512),depth=64,channels=8)
        U.compute_demo(s,d.id,large)
        @test d.state==:failed && isnothing(d.process)
        @test p.last.state=="budget" && p.last.estimate>p.last.limit
        U.invalidate!(d)
        put(i)=U.cached_plane(()->string(i)^U.MIB,s,d.id,(:test,i))
        for i in 1:4
            put(i)
        end
        put(1)
        put(5)
        @test first.(c.entries)==[(:test,i) for i in (3,4,1,5)]
        @test c.bytes==4U.MIB && c.hits==1 && c.misses==5
        put(12345)
        @test c.bytes==4U.MIB && length(c.entries)==4
        U.cached_plane(s,d.id,(:late,)) do
            U.command(s,:owner,"compute:1:clear")
            "late"
        end
        @test c.bytes==0 && isempty(c.entries)
        for i in 1:78
            U.cached_plane(()->"abcd",s,d.id,(:small,i))
        end
        @test length(c.entries)==64 && c.bytes==256
        U.invalidate!(d)
        @test isempty(c.entries)
        d.state=:ready
        d.file=(;dims=(8,8),depth=4,channels=1,fov=(80.,80.,40.))
        a=ones(ComplexF32,8,8,4)
        d.result=U.ViewerResult(a,1f0,"test","")
        r(i)=U.Multiplanar.request(s,"mpr:1:$(d.id):1:1:0:$i:1:1").view
        @test r(1).intensity==1
        @test c.misses==3
        @test r(2).intensity==1 && c.hits==2 && c.misses==4
        U.command(s,:owner,"compute:2:cpu:1:0:0")
        @test isempty(c.entries) && r(1).intensity==1 && c.bytes==0
        @test d.result.volume===a
        U.command(s,:owner,"compute:3:auto:1:0:4")
        @test U.prefer_cuda(s)
        r(1)
        @test c.bytes>0
    finally
        close(s)
    end
    @test c.bytes==0 && isnothing(d.result)
end

if get(ENV,"MRIUI_TEST_CUDA","")=="1"
    @testset "M21 CUDA preference and CPU reference" begin
        U=MRIRecoUI
        s=U.serve(open_browser=false,check_cuda=true)
        try
            U.demo_command!(s,"demo:0")
            wait(s.demo.task)
            gpu=s.compute.last
            @test gpu.device=="CUDA GPU" && gpu.elapsed>0
            image=s.demo.result.volume
            U.demo_command!(s,"dismiss:1")
            threads=min(2,U.WORKER_THREADS)
            U.compute_command!(s,"compute:0:cpu:$threads:0:4")
            U.demo_command!(s,"demo:2")
            wait(s.demo.task)
            cpu=s.compute.last
            @test cpu.device=="CPU" && cpu.elapsed>0 && cpu.threads==threads
            @test s.demo.result.volume≈image rtol=2e-6
            @info "M21 direct wall times and worker peaks" gpu cpu
        finally
            close(s)
        end
    end
end
