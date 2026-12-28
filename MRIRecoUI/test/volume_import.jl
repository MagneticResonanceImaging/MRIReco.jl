using Test, MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"),
                   (:ArrayReader,"array_reader"),(:OutputWriter,"output_writer"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
isdefined(@__MODULE__,:multichannel_fixture) || include("multichannel_fixture.jl")
@testset "V04 volume import and paired ADC projections" begin
    U=MRIRecoUI
    R=U.MRDReader
    V=U.Volume3D
    O=U.OutputWriter
    stamp(p)=string(U.stamp(stat(p)))
    block(path;unit="cycles/pixel",family=:other)=R.inspect(read(path);
        consume=(rows,m,plans)->R.volume_block(rows,m,only(plans);unit,family))
    mktempdir() do dir
        path(n)=joinpath(dir,n)
        pose=(x=(1.,0.,0.),y=(0.,1.,0.),z=(0.,0.,1.),center=(10.,20.,30.))
        geo=R.volume_geometry((grid=[4,6,8],fov=[40.,60.,80.]),pose)
        @test geo.pose.origin==(-5.,-5.,-5.)
        @test isnothing(R.volume_geometry((grid=[4,6,8],fov=[40.,60.,80.]),nothing).pose)
        cart=path("cart.h5")
        fixture=multichannel_fixture(cart)
        b=block(cart)
        @test all(V.acquired_mask(b))
        @test V.spacing(b.geometry)==(5.,5.,4.)
        @test b.channels==[0,1]
        @test V.source_rows(b)==collect(120:-1:1)
        @test V.coordinates(b,1)[:,1]==[-0.5,-0.5,-0.4]
        @test length(R.volume_review(b;limit=12).points)==12
        fft=R.FFTW
        expected=fft.fftshift(fft.fft(fft.ifftshift(fixture.source,(1,2,3)),(1,2,3)),(1,2,3))
        @test reshape(b.signal,size(expected))≈expected
        signal=reshape(ComplexF32.(1:160),16,5,2)
        nodes=zeros(Float32,3,16,5)
        for i in 1:16,j in 1:5
            nodes[:,i,j].=Float32[(i-8)/32,(j-3)/10,(mod(i+j,5)-2)/10]
        end
        table=IOBuffer()
        println(table,"sample,profile,kz,kx,ky")
        for j in 1:5,i in 1:16
            println(table,join((i,j,nodes[3,i,j],nodes[1,i,j],nodes[2,i,j]),","))
        end
        csv=take!(table)
        decode(bytes,mapping)=U.ArrayReader.volume_nodes(U.SiemensReader,bytes,".csv",16,5,
            (16,20,12),(160.,200.,60.),2.,["cycles/pixel","auto",mapping,""],3)
        @test decode(csv,"xyz+++")==nodes
        @test decode(csv,"zyx++-")[3,:,:]==-nodes[1,:,:]
        csv[findfirst(==(UInt8('1')),csv)]=UInt8('2')
        @test_throws U.SiemensReader.Rejected decode(csv,"xyz+++")
        p=path("signal.npy")
        t=path("nodes.npy")
        O.npy(p,permutedims(signal,(3,2,1)))
        O.npy(t,permutedims(nodes,(2,3,1)))
        function ingest(name;kind="xyz",order="cps",layout="spd",mapping="xyz+++",units="cycles/pixel")
            req=Dict("kind"=>"K-space","dataset"=>1,"path"=>p,"stamp"=>stamp(p),"out"=>path(name),
                "depth"=>"12","options"=>split("$kind $order 16 5 2 16 20 160 200 60 2 63860000"),
                "trajectory"=>Dict("path"=>t,"stamp"=>stamp(t),"options"=>[units,layout,mapping,""]))
            U.ArrayReader.ingest(req)
        end
        m=ingest("volume.mrd")
        v=only(m.volume.reports)
        @test v.spacing==(10.,10.,5.)
        @test v.samples==80 && v.channels==2 && !v.patient
        @test v.points[20]==Tuple(nodes[:,4,2])
        explicit=block(path("volume.mrd"))
        @test explicit.signal==reshape(signal,:,2)
        @test V.coordinates(explicit,3)==nodes[:,:,3]
        @test_throws Exception ingest("bad.mrd";layout="psd")
        @test_throws Exception ingest("bad.mrd";order="spc")
        @test_throws Exception ingest("bad.mrd";units="unknown")
        @test_throws Exception ingest("bad.mrd";mapping="xxx+++")
        O.npy(t,permutedims(nodes.*reshape(Float32[100,100,200],3,1,1),(2,3,1)))
        ingest("meters.mrd";units="cycles/m")
        @test block(path("meters.mrd")).sampling.xyz≈explicit.sampling.xyz
        @test_throws Exception ingest("bad.mrd")
        planar=copy(nodes)
        planar[3,:,:].=0
        O.npy(t,planar)
        @test_throws Exception ingest("flat.mrd";layout="dsp")
        planar[3,:,:].=planar[1,:,:]
        O.npy(t,planar)
        @test_throws Exception ingest("tilted.mrd";layout="dsp")
        O.npy(t,nodes[1:2,:,:])
        O.npy(p,repeat(reshape(signal,16,5,1,2),1,1,4,1))
        stack=ingest("stack.mrd";kind="stars",order="spzc",layout="dsp",mapping="xy++")
        @test only(stack.volume.reports).partitions==4
        @test only(stack.volume.reports).repeated
        sb=block(path("stack.mrd");family=:stars)
        @test V.coordinates(sb,6)[3,1]==-0.25
        @test V.coordinates(sb,6)[1:2,:]==nodes[1:2,:,1]
        @test sb.signal==repeat(reshape(signal,:,2),4,1)
        @test_throws Exception block(path("stack.mrd"))
        sb.sampling.xy[1,81]+=0.05f0
        @test !R.volume_review(sb).repeated
        @test length(R.volume_review(sb;limit=1).points)==1
        @test_throws R.Rejected R.scale_volume!(fill(Inf,3,2),(8,8,8),(80.,80.,80.),"cycles/m")
        @test R.scale_volume!(fill(pi/2,3,1),(8,8,8),(80.,80.,80.),"rad/pixel")≈fill(0.25,3,1)
        @test R.scale_volume!(fill(2.,3,1),(8,8,8),(80.,80.,80.),"grid")==fill(0.25,3,1)
        raw=R.MRIFiles.RawAcquisitionData(R.MRIFiles.ISMRMRDFile(path("volume.mrd")))
        delete!(raw.params,"trajectoryDescription")
        h=raw.profiles[2].head
        h.flags=R.M.ACQ_IS_REVERSE
        h.discard_post=2
        unknown=path("unknown.mrd")
        R.MRIFiles.save(R.MRIFiles.ISMRMRDFile(unknown),raw)
        @test only(R.inspect(read(unknown)).volume.reports).block==:units
        bb=block(unknown)
        @test V.signalview(bb,2)==signal[14:-1:1,2,:]
        @test V.coordinates(bb,2)==nodes[:,14:-1:1,2]
        @test length(only(R.inspect(read(unknown);unit="cycles/pixel").volume.reports).points)==78
    end
end
