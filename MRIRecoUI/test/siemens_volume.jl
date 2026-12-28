using Test, MRIRecoUI
isdefined(@__MODULE__,:synthetic_raid) || include("siemens_fixture.jl")
for (sym,file) in ((:Phantom,"phantom"),(:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"),
    (:OutputWriter,"output_writer"),(:file_plane,"file_plane"),(:RadialVolume,"radial3d_worker"),
    (:siemens_image,"siemens_volume_worker"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end

@testset "V07 selected Siemens volume and MRD parity" begin
    U=MRIRecoUI
    S=U.SiemensReader
    mktempdir() do dir
        path=joinpath(dir,"example.dat")
        inspect(g=0)=open(io->S.inspect(io;selection=g).detail,path)
        synthetic_raid(path;planar=true,pulseq=true)
        @test !inspect().volume.candidate
        plane=inspect()
        for dim in (3,4)
            status=S.volume_status(plane,(;plane.conversion...,grid=(nothing,64,1)),plane.volume.groups,0,dim,false,false)
            @test !status.candidate && !status.external
        end
        synthetic_raid(path;echoes=2)
        @test inspect().grouped
        @test !inspect().volume.cart
        @test_throws S.Rejected inspect(3)
        for g in 1:2
            d=inspect(g)
            @test d.volume.cart && d.profiles==4 && d.volume.groups[g].key[2]==g-1
            raw=open(io->S.siemens_raw(io,d),path)
            @test all(p.head.channel_mask[1]==6 for p in raw.profiles)
            @test all(p.head.idx.contrast==g-1 for p in raw.profiles)
            @test real(raw.profiles[1].data[1])==1+1000(g-1)
            out=joinpath(dir,"$g.mrd")
            open(io->S.convertSiemensToMRD(io,d,out,63860000),path)
            x=U.siemens_image(raw,d)
            @test x≈U.file_plane(read(out),(0,g-1,0),(4,2,2);channels=2)
        end
        synthetic_raid(path;partial=true)
        d=inspect()
        @test d.volume.partial
        raw=open(io->S.siemens_raw(io,d),path)
        @test_throws Exception U.siemens_image(raw,d)
        @test all(isfinite,U.siemens_image(raw,d;zerofill=true))
        synthetic_raid(path;pulseq=true,adc=32,profiles=16)
        d=inspect()
        @test d.volume.external && d.volume.sequence
        @test S.sequence_evidence(path,d)==:absent
        write(path*".1.seq","[ADC]\n1 32 2000 0 0 0\n")
        @test S.sequence_evidence(path,d)==:compatible
        write(path*".1.seq","[ADC]\n1 32 1000 0 0 0\n")
        @test S.sequence_evidence(path,d)==:different
        @test_throws S.Rejected open(io->S.siemens_raw(io,d),path)
        for mode in (:radial,:spiral)
            nodes=zeros(Float32,3,32,32)
            for p in 1:32, j in 1:32
                z=(2p-33)/32
                t=(j-1)/31
                a=2pi*(p*0.381966+(mode==:radial ? 0 : 2t))
                nodes[:,j,p].=0.44t.*(sqrt(1-z*z)*cos(a),sqrt(1-z*z)*sin(a),z)
            end
            file=joinpath(dir,"$mode.npy")
            U.OutputWriter.npy(file,permutedims(nodes,(2,3,1)))
            sig=Dict("path"=>file,"stamp"=>string(U.stamp(stat(file))),
                "options"=>split("nominal cycles/pixel spd xyz+++ 16 12 160 120 80 nodes 8 confirmed"))
            b=open(io->S.bound_trajectory(io,path,d,sig),path)
            @test b.detail.xyz.kind==mode && b.nodes==nodes
            @test_throws Exception S.valid_volume_nodes(b.detail,zero(nodes))
            out=joinpath(dir,"$mode.mrd")
            open(io->S.convertSiemensToMRD(io,b.detail,out,63860000;nodes),path)
            raw=open(io->S.siemens_raw(io,b.detail;nodes),path)
            x=U.siemens_image(raw,b.detail)
            args=mode==:radial ? ["radial3d","1","cycles/pixel"] : ["spiral3d","1","cycles/pixel","other"]
            @test x≈U.RadialVolume.run(args,read(out),identity)
            sig["stamp"]="stale"
            @test_throws S.Rejected open(io->S.bound_trajectory(io,path,d,sig),path)
        end
    end
end
