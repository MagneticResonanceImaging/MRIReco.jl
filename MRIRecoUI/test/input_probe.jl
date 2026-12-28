using Test, MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"),
                   (:OutputWriter,"output_writer"),(:ProbeCatalog,"probe_catalog"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
isdefined(@__MODULE__,:synthetic_raid) || include("siemens_fixture.jl")

@testset "V02 content probes and companion catalog" begin
    U=MRIRecoUI
    P=U.InputProbe
    O=U.OutputWriter
    R=U.SiemensReader
    mktempdir() do tmp
        root=realpath(tmp)
        path(name)=joinpath(root,name)
        inspect(p)=U.ProbeCatalog.inspect(p,string(U.stamp(stat(p))))
        dat=path("secret.mrd")
        synthetic_raid(dat;planar=true,pulseq=true)
        @test P.detect(dat)==".dat"
        mrd=path("private.npy")
        U.MRDReader.example(mrd)
        @test inspect(mrd).format==".mrd"
        raw=path("hidden.dat")
        data=reshape(ComplexF32.(1:256),2,8,16)
        O.npy(raw,data)
        @test P.detect(raw)==".npy"
        @test only(inspect(raw).signal).dims==size(data)
        @test R.signal_array(P.numeric(read(raw))...,1)==data
        coord=path("unknown.bin")
        nodes=ones(Float32,3,16,8)
        O.JLD2.jldsave(coord;private=nodes)
        info=inspect(coord)
        @test info.format==".jld2" && isempty(info.signal)
        @test only(info.nodes).dims==size(nodes)
        @test only(info.nodes).label=="Array 1"
        t=path("coords")
        write(t,"kx\tky\n0.0\t0.1\n0.1\t0.2\n")
        @test P.detect(t)==".csv"
        @test String(first(P.numeric(read(t))))=="kx,ky\n0.0,0.1\n0.1,0.2\n"
        csv=path("text.mat")
        write(csv,"sample;profile;channel;real;imag\n1;1;1;2;3\n2;1;1;4;5\n")
        @test only(inspect(csv).signal).dims==(2,1,1)
        @test vec(R.signal_array(P.numeric(read(csv))...,1))==ComplexF32[2+3im,4+5im]
        archive=path("mixed.xyz")
        O.npy(path("nodes.npy"),nodes)
        R.Z.ZipWriter(archive) do z
            R.Z.zip_writefile(z,"signal.npy",read(raw))
            R.Z.zip_writefile(z,"nodes.npy",read(path("nodes.npy")))
        end
        catalog=inspect(archive)
        @test only(catalog.signal).index==1 && only(catalog.nodes).index==2
        @test P.detect(archive)==".npz"
        @test !occursin("private",U.JSON.json(info))
        bad=path("unsafe.npz")
        R.Z.ZipWriter(bad) do z
            R.Z.zip_writefile(z,"nested.zip",read(archive))
        end
        @test_throws R.Rejected inspect(bad)
        @test_throws R.Rejected R.signal_array(read(bad),".npz",1)
        large=path("large.zip")
        R.Z.ZipWriter(large) do z
            for i in 1:65
                R.Z.zip_writefile(z,"data$i.npy",read(raw))
            end
        end
        @test_throws R.Rejected inspect(large)
        object=read(raw)
        object[first(findfirst(codeunits("c8"),object))]=UInt8('O')
        @test_throws R.Rejected R.npy_header(IOBuffer(object),length(object);signal=true)
        fake=path("false.dat")
        write(fake,"not a Siemens measurement")
        @test_throws U.ProbeFailure U.selected_inputs([fake],false)
        truncated=path("bad.npy")
        write(truncated,read(raw)[1:end-1])
        @test_throws R.Rejected inspect(truncated)
        @test_throws Exception U.ProbeCatalog.inspect(raw,"stale")
        @test P.signature(zeros(UInt8,100))==""
        @test P.signature([zeros(UInt8,124);0x00;0x01;0x49;0x4d])==".mat"
        @test P.signature([zeros(UInt8,512);P.HDF])==".jld2"
        selection=U.selected_inputs([raw,coord,t,dat,mrd,bad,truncated],false)
        @test [r.kind for r in selection.rows]==["K-space","Siemens","MRD"]
        @test selection.report.rejected==2
        @test length(selection.companions)==2
        @test selection.rows[1].info==".npy"
        @test selection.rows[3].info==".mrd"
        s=U.serve(open_browser=false,check_cuda=false)
        try
            s.controller=:owner
            U.install_selection!(s,selection)
            snap=U.JSON.json(U.workspace_snapshot(s.workspace))
            @test !occursin(r"secret|private|hidden|unknown.bin",snap)
            U.command(s,:guest,"pick:0:companion:array:1")
            @test isnothing(s.workspace.ktraj)
            U.command(s,:owner,"pick:0:companion:array:1")
            @test s.workspace.ktraj.path==coord
            write(t,"changed")
            U.command(s,:owner,"pick:1:companion:array:2")
            @test s.workspace.state==:invalid
        finally
            close(s)
        end
    end
end
