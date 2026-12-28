using Test, MRIRecoUI
for (sym,file) in ((:Phantom,"phantom"),(:Coils,"coils"),(:MRDReader,"mrd_reader"),
                   (:SiemensReader,"siemens_reader"),(:SenseSolver,"sense_solver"),
                   (:radial_direct,"radial_plane"),(:OutputWriter,"output_writer"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end

@testset "T05 canonical reconstruction and replay" begin
    U=MRIRecoUI
    R,S,O=U.SiemensReader,U.SenseSolver,U.OutputWriter
    ns,np=16,21
    d=(;samples=ns,profiles=np,dwell=2.0,channels=2,conversion=(;))
    dims=(24,16)
    fov=(240,160,5)
    opts=["measured","cycles/pixel","dsp","xy++","24","16","240","160","5","","confirmed"]
    nodes=zeros(Float32,2,ns,np)
    # Full spokes with nonuniform sampling. Distinct angles label profiles.
    for p in 1:np, (i,r) in enumerate(range(-1,1,length=ns))
        nodes[:,i,p].=0.45r*abs(r).*[cospi(p/np),sinpi(p/np)]
    end
    mktempdir() do dir
        function npy(a;rowmajor=false)
            local path=joinpath(dir,"sample.npy")
            O.npy(path,a)
            bytes=read(path)
            if rowmajor
                offset=10+Int(bytes[9])+256Int(bytes[10])
                header=String(bytes[11:offset])
                bytes[11:offset].=codeunits(replace(header,"True"=>"False"," }"=>"}"))
                bytes[offset+1:end].=reinterpret(UInt8,vec(permutedims(a,reverse(1:ndims(a)))))
            end
            bytes
        end
        for layout in ("dsp","dps","sdp","spd","pds","psd"), c in (false,true)
            perm=Tuple(findfirst(==(k),"dsp") for k in layout)
            opt=copy(opts)
            opt[3]=layout
            a=R.import_nodes(npy(permutedims(nodes,perm);rowmajor=c),".npy",d,opt)
            @test a.nodes==nodes
        end
        for (unit,factor) in (("cycles/m",100),("rad/m",200pi),("rad/pixel",2pi),("grid",collect(dims)))
            opt=copy(opts)
            opt[2]=unit
            a=R.import_nodes(npy(Float32.(nodes .* factor)),".npy",d,opt)
            @test maximum(abs,a.nodes-nodes)<=1e-6
        end
        path=joinpath(dir,"compressed.npz")
        R.Z.ZipWriter(path) do z
            R.Z.zip_newfile(z,"private_key.npy";compress=true)
            write(z,npy(nodes))
        end
        opts[10]="#1"
        imported=R.import_nodes(read(path),".npz",d,opts)
        @test imported.nodes==nodes
        @test imported.detail.trajectory.provenance.selection==[1]
        @test !occursin("private_key",U.JSON.json(imported.detail))
        @test imported.detail.trajectory.source=="measured"
        @test imported.detail.trajectory.variable
        # Two off-centre point sources with distinct phase and coil weights.
        x,y=eachrow(reshape(nodes,2,:))
        u=cispi.(-2 .* (3x.-2y))
        v=cispi.(-2 .* (x.+4y))
        signal=ComplexF32.([u.+0.3im.*v 0.7im.*u.+0.2.*v])
        t=imported.detail.trajectory
        run(k,a)=U.radial_direct(a,k,t,dims,fov)
        ref=run(nodes,signal)
        actual=run(imported.nodes,signal)
        rel(x,y)=sqrt(sum(abs2,x-y)/sum(abs2,x))
        @test rel(ref,actual)<1e-5
        @test rel(ref[:,:,2:end],actual[:,:,2:end])<1e-5
        peak=argmax(abs.(actual[:,:,1]))
        @test peak==CartesianIndex(16,7)
        @test abs(angle(actual[peak,3]/actual[peak,2])-pi/2)<0.15
        @test argmax(abs.(ref[:,:,1]))==peak
        @test rel(0.5f0.*ref,run(nodes,signal.*0.5f0))<1e-5
        acq=S.radial((;nodes,signal,t,dims,fov))
        adc=[0.01p+i*2e-6 for p in 1:np for i in 0:ns-1]
        field=(;map=fill(1im,dims),echo=1.5,dwell=2.0,adc)
        S.field_encoding(acq,field,Array)
        @test S.M.trajectory(acq).times ≈ repeat(Float32.(((0:ns-1).-1.5).*2e-6),np)
        @test_throws Exception S.field_encoding(acq,(;field...,adc=adc[1:end-1]),Array)
    end
end
