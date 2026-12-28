using Test, MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"),
                   (:ArrayReader,"array_reader"),(:OutputWriter,"output_writer"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
@testset "Standalone complex k-space" begin
    U=MRIRecoUI
    R=U.SiemensReader
    O=U.OutputWriter
    mktempdir() do dir
        path(n)=joinpath(realpath(dir),n)
        data=reshape(ComplexF32.(1:256,256:-1:1),2,8,16)
        p=path("signal.npy")
        O.npy(p,data)
        bytes=read(p)
        @test R.signal_array(bytes,".npy",1)==data
        @test_throws R.Rejected R.numeric_npy(bytes)
        @test_throws R.Rejected R.signal_array(bytes[1:end-1],".npy",1)
        O.JLD2.jldsave(path("signal.jld2");signal=data)
        @test R.signal_array(read(path("signal.jld2")),".jld2",1)==data
        R.Z.ZipWriter(path("signal.npz")) do z
            R.Z.zip_writefile(z,"signal.npy",bytes)
        end
        @test R.signal_array(read(path("signal.npz")),".npz",1)==data
        csv=path("signal.csv")
        open(csv,"w") do f
            println(f,"channel,profile,sample,imag,real")
            for i in reverse(CartesianIndices(data))
                c,j,k=Tuple(i)
                println(f,join((c,j,k,imag(data[i]),real(data[i])),","))
            end
        end
        @test R.signal_csv(read(csv))==permutedims(data,(3,2,1))
        @test_throws Exception R.signal_csv(Vector{UInt8}(codeunits("channel,profile,sample,imag,real\n1,1,2,1,1\n1,1,2,1,1\n")))
        stamp(f)=string(U.stamp(stat(f)))
        out=path("result.mrd")
        req=Dict{String,Any}("kind"=>"K-space","dataset"=>1,"path"=>p,"stamp"=>stamp(p),"out"=>out,
                            "options"=>split("cartesian cps 16 8 2 16 8 140 140 10 2 63860000"))
        m=U.ArrayReader.ingest(req)
        @test m.grid==[16,8,1] && isnothing(m.trajectory)
        raw=R.MRIFiles.RawAcquisitionData(R.MRIFiles.ISMRMRDFile(out))
        @test raw.profiles[3].data==permutedims(data[:,3,:])
        req["options"][2]="spc"
        @test_throws Exception U.ArrayReader.ingest(req)
        v=path("volume.npy")
        O.npy(v,repeat(reshape(data,2,1,8,16),1,3,1,1))
        req["options"][2]="czps"
        req["path"],req["stamp"],req["out"]=v,stamp(v),path("volume.mrd")
        m=U.ArrayReader.ingest(req)
        @test m.grid==[16,8,3] && isnothing(only(m.preparation.options).block)
        req["options"][1]="spiral"
        @test_throws Exception U.ArrayReader.ingest(req)
        req["path"],req["stamp"],req["out"]=p,stamp(p),path("spiral.mrd")
        req["options"]=split("spiral cps 16 8 2 16 16 140 140 10 2 63860000")
        t=path("coords.npy")
        for spiral in (true,false)
            coords=zeros(Float32,16,8,2)
            for i in 1:16,j in 1:8
                u=(i-1)/15
                z=0.45u*cispi(2*((spiral ? 2u : 0)+j/8))
                coords[i,j,:].=(real(z),imag(z))
            end
            O.npy(t,coords)
            req["trajectory"]=Dict("path"=>t,"stamp"=>stamp(t),"options"=>["cycles/pixel","auto","xy++",""])
            m=U.ArrayReader.ingest(req)
            @test m.trajectory.spiral==spiral && isnothing(m.trajectory.radialBlock)
            req["options"][1]=spiral ? "radial" : "spiral"
            req["out"]=path("radial.mrd")
            @test_throws Exception U.ArrayReader.ingest(req)
        end
    end
end
