using Test, MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:ArrayReader,"array_reader"),(:OutputWriter,"output_writer"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
isdefined(@__MODULE__,:synthetic_raid) || include("siemens_fixture.jl")
@testset "MRIRecoUI M16" begin
    U = MRIRecoUI
    mktempdir() do dir
        root = realpath(dir)
        path(x)=joinpath(root,x)
        synthetic_raid(path("PRIVATE.dat"))
        synthetic_raid(path("another.DAT"))
        write(path("PRIVATE.dat.1.trajectory.csv"),"nodes")
        write(path("acqp"),"##TITLE=Test")
        write(path("method"),"##TITLE=Test")
        write(path("fid"),"test")
        mkdir(path("pdata"))
        selection=U.selected_inputs([root],true)
        @test length(selection.rows)==2
        @test selection.report.trajectories==1 && selection.report.bruker && selection.report.params
        @test selection.report.raw=="fid" && selection.report.images
        @test length(U.selected_inputs([path("PRIVATE.dat")],false).rows)==1
        s=U.serve(open_browser=false,check_cuda=false)
        try
            s.controller=:owner
            U.install_selection!(s,selection)
            @test !occursin("PRIVATE",U.JSON.json(U.workspace_snapshot(s.workspace)))
            U.command(s,:guest,"pick:0:down:1")
            @test s.workspace.rows[1].number==1
            U.command(s,:owner,"pick:0:down:1")
            @test s.workspace.rows[1].number==2
            U.command(s,:owner,"pick:0:up:2")
            @test s.workspace.rows[1].number==2
            U.command(s,:owner,"pick:1:formats:111")
            @test s.workspace.formats=="111"
            U.dat_command!(s,"dat:$(s.dat.revision):refresh")
            @test length(s.dat.entries)==2
            s.workspace.state=:busy
            U.command(s,:owner,"pick:2:cancel")
            @test s.workspace.state==:cancelled
            s.dat.selected=first(s.dat.entries).id
            s.demo.file=(;dat=true,example=false,depth=1,channels=1)
            result=U.ViewerResult(ones(ComplexF32,8,8,1),1f0,"fixture","")
            U.queue_output!(s,result)
            wait(only(s.workspace.writers))
            saved=only(s.workspace.saves)
            @test saved.state=="saved"
            @test isfile(path(joinpath(saved.label,"Direct","julia","reconstruction.jld2")))
            s.workspace.formats="000"
            U.queue_output!(s,result)
            @test length(s.workspace.saves)==1
        finally
            close(s)
        end
        data = reshape(ComplexF32.(1:384),16,12,2)
        write(path("raw.c64"),permutedims(data,(3,1,2)))
        write(path("bart.cfl"),data)
        write(path("bart.hdr"),"# Dimensions\n16 12 1 2 1\n")
        function ingest(name,kind,opts)
            file=path(name)
            out=path(U.secret()*".mrd")
            args=Dict("path"=>file,"kind"=>kind,"options"=>split(opts*":100:100:5:2:63860000",":"),
                      "stamp"=>string(U.checked_stamp(root,file)),"out"=>out)
            U.ArrayReader.ingest(args)
            U.MRDReader.M.RawAcquisitionData(U.MRDReader.MRIFiles.ISMRMRDFile(out))
        end
        for (name,kind,opt) in (("raw.c64","Array","cartesian:csp:16:12:2:16:12"),
                                ("bart.cfl","CFL","cartesian:spc:16:12:2:16:12"))
            raw=ingest(name,kind,opt)
            @test raw.profiles[4].data==data[:,4,:]
            @test raw.profiles[4].head.sample_time_us==2
        end
        @test_throws Exception ingest("bart.cfl","CFL","cartesian:spc:12:16:2:12:16")
        nodes = zeros(Float32,2,16,12)
        for j in 1:12,i in 1:16
            nodes[:,i,j] .= (cospi(j/6),sinpi(j/6)).*(0.4*((i-1)/15)^2)
        end
        write(path("raw.nodes.f32"),nodes)
        write(path("scan.df"),Int32[0,16,12,1],data[:,:,1])
        write(path("scan.traj"),Int32[0,16,12,1],nodes)
        for (name,kind,opt) in (("raw.c64","Array","radial:csp:16:12:2:16:16"),
                                ("scan.df","DF","radial:spc:16:12:1:16:16"))
            raw=ingest(name,kind,opt)
            @test raw.profiles[7].traj==nodes[:,:,7]
            @test raw.profiles[7].data[:,1]==data[:,7,1]
        end
        write(path("scan.traj"),"invalid")
        @test_throws Exception ingest("scan.df","DF","radial:spc:16:12:1:16:16")
        O=U.OutputWriter
        for method in ("RSS","CG-SENSE")
            O.store(root,"111",Dict{String,Any}("method"=>method,"depth"=>1),data)
            saved=O.JLD2.load(path(joinpath(method,"julia","reconstruction.jld2")))
            @test saved["magnitude"]==abs.(data[:,:,1:1])
            @test method=="RSS" ? saved["coil_images"][:,:,1,1]==data[:,:,2] : saved["image"]==data[:,:,1:1]
            @test isfile(path(joinpath(method,"numpy","magnitude","image.npy")))
            @test read(path(joinpath(method,"png","magnitude","slice-0001.png")))[1:4]==UInt8[137,80,78,71]
        end
    end
end
@testset "M16 single-plane Bruker FLASH" begin
    U=MRIRecoUI
    mktempdir() do dir
        root=realpath(dir)
        path(x)=joinpath(root,x)
        write(path("acqp"),raw"""
##$GO_raw_data_format=GO_32BIT_SGN_INT
##$BYTORDA=little
##$GO_block_size=Standard_KBlock_Format
##$ACQ_dim=2
##$NSLICES=1
##$NR=1
##$ACQ_n_echo_images=1
##$ACQ_phase_factor=1
##$NI=1
##$ACQ_size=( 2 )
32 8
""")
        write(path("method"),raw"""
##$PVM_SpatDimEnum=<2D>
##$Method=<Bruker:FLASH>
##$PVM_EncNReceivers=2
##$PVM_EncMatrix=( 2 )
16 8
##$PVM_EncSteps1=( 8 )
3 2 1 0 -1 -2 -3 -4
""")
        a=reshape(complex.(Int32.(1:1024),Int32(-3)),128,8)
        write(path("fid"),a)
        r=only(U.selected_inputs([root],true).rows)
        @test r.kind=="Bruker"
        out=path("prepared.mrd")
        req=Dict("path"=>path("fid"),"kind"=>r.kind,"stamp"=>string(r.entry.stamp),
            "headers"=>r.headers,"out"=>out,"options"=>split("cartesian:spc:16:8:2:16:8:100:100:5:2:63860000",":"))
        U.ArrayReader.ingest(req)
        raw=U.MRDReader.M.RawAcquisitionData(U.MRDReader.MRIFiles.ISMRMRDFile(out))
        @test raw.profiles[1].data==reshape(a[1:32,8],16,2)
        @test raw.profiles[8].data==reshape(a[1:32,1],16,2)
        write(path("method"),replace(read(path("method"),String),"3 2 1"=>"2 2 1"))
        @test_throws Exception U.bruker_grid(root)
        @test_throws Exception U.ArrayReader.ingest(req)
    end
end
