MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","radial_plane.jl"))
@testset "MRIRecoUI F03" begin
    U = MRIRecoUI
    R = U.SiemensReader
    mktempdir() do dir
        path = joinpath(realpath(dir),"PRIVATE.dat")
        csv = path*".1.trajectory.csv"
        out = joinpath(dir,"radial.mrd")
        trajectory_fixture(path;grid=16)
        for nc in (1,3)
            synthetic_raid(path;planar=true,pulseq=true,channels=collect(1:nc))
            request = Dict("path"=>path,"measurement"=>1,"signature"=>string(U.stamp(stat(path))),
                           "trajectory"=>string(U.stamp(stat(csv))))
            a = open(path) do io
                d = R.inspect(io).detail
                b = R.bound_trajectory(io,path,d,request["trajectory"])
                isfile(out) && rm(out)
                R.convertSiemensToMRD(io,b.detail,out,63860000;nodes=b.nodes)
                b
            end
            t = a.detail.trajectory
            @test isnothing(t.radialBlock)
            @test R.radial_report(t,(3,3,1),nc).radialBlock==:grid
            @test R.radial_report(t,(16,16,1),65).radialBlock==:budget
            @test R.radial_report(t,(16,16,1),nc;ordinal=false).radialBlock==:order
            @test R.radial_report((;t...,normalized=false),(16,16,1),nc).radialBlock==:units
            bad = copy(a.nodes)
            bad[:,2:3,1] .= bad[:,3:-1:2,1]
            @test !R.sampling_report(bad,2,"embedded").ordered
            bad[:,:,1] .= bad[:,:,2]
            @test !R.sampling_report(bad,2,"embedded").diverse
            @test_throws ErrorException U.radial_direct(zeros(ComplexF32,8,nc),a.nodes,t,(16,16),(160.,160.,5.))
            @test_throws ErrorException U.radial_direct(ones(ComplexF32,8,nc),permutedims(a.nodes,(2,1,3)),t,(16,16),(160.,160.,5.))
            stages=String[]
            native = U.radial_dat(request,s->push!(stages,s))
            @test stages==(nc==1 ? ["coordinates","density","adjoint"] : ["coordinates","density","adjoint","combine"])
            embedded = U.radial_mrd(read(out))
            @test native≈embedded
            @test size(native)==(16,16,nc==1 ? 1 : 1+nc)
            @test all(isfinite,native) && maximum(abs,native)>0
            @test all(iszero,native[1,1,:])
            nc>1 && @test native[:,:,1]≈sqrt.(dropdims(sum(abs2,native[:,:,2:end];dims=3);dims=3))
            signal = ComplexF32[complex(i+10p,c) for i in 1:4,p in 0:1,c in 1:nc]
            M = U.Phantom.MRIReco
            tr = M.Trajectory(reshape(a.nodes,2,:),2,4;circular=true,AQ=8e-6)
            acq = M.AcquisitionData([tr],reshape([reshape(signal,8,nc)],1,1,1);
                                    encodingSize=(16,16),fov=(160.,160.,5.))
            ref = parent(M.reconstruction(acq,Dict{Symbol,Any}(:reco=>"direct",:reconSize=>(16,16))))
            @test native[:,:,end-nc+1:end]≈reshape(ref,16,16,nc)
        end
        s = serve(input_root=dir,open_browser=false)
        try
            key=String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                readstate(ws)
                id=only(action(ws,"mrd:0:refresh")["mrd"]["files"])["id"]
                action(ws,"mrd:1:$id")
                wait(s.mrd.task)
                @test action(ws,"mrd:1:radial-confirmed")["demo"]["state"]=="idle"
                @test action(ws,"mrd:2:radial-confirmed")["demo"]["state"]=="running"
                # Poll like the browser while a cold worker compiles. HTTP 1
                # closes idle WebSockets after 30 seconds.
                while timedwait(()->istaskdone(s.demo.task),5)==:timed_out
                    action(ws,"status")
                end
                wait(s.demo.task)
                result=action(ws,"status")["demo"]
                @test result["state"]=="ready" && result["file"]["radial"]
                @test result["coils"]["count"]==3
                @test !occursin("PRIVATE",JSON.json(result))
                @test action(ws,"view:1:2:phase")["demo"]["view"]==[2,"phase"]
                @test action(ws,"dismiss:1")["demo"]["state"]=="idle"
                id=only(action(ws,"dat:0:refresh")["dat"]["files"])["id"]
                action(ws,"dat:1:$id")
                wait(s.dat.task)
                @test action(ws,"dat:2:radial-confirmed")["demo"]["state"]=="idle"
                action(ws,"dat:2:attach")
                wait(s.dat.task)
                write(csv,"changed")
                action(ws,"dat:3:radial-confirmed")
                wait(s.demo.task)
                @test action(ws,"status")["demo"]["state"]=="failed"
                @test isnothing(s.demo.result)
            end
        finally
            close(s)
        end
    end
end
