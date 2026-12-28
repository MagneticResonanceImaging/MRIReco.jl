using Test,MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"),
                   (:ArrayReader,"array_reader"),(:OutputWriter,"output_writer"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end

# Independent little-endian MATLAB v5 numeric fixture.
function volume_mat5(file,key,a)
    function element(io,kind,data)
        n=sizeof(data)
        write(io,UInt32(kind),UInt32(n),data,zeros(UInt8,mod(-n,8)))
    end
    m=IOBuffer()
    element(m,6,UInt32[eltype(a)<:Complex ? 0x807 : 7,0])
    element(m,5,Int32[size(a)...])
    element(m,1,codeunits(key))
    element(m,7,real.(a))
    eltype(a)<:Complex && element(m,7,imag.(a))
    open(file,"w") do io
        write(io,rpad("MATLAB 5.0 MAT-file",116),zeros(UInt8,8),UInt8[0,1,73,77])
        element(io,14,take!(m))
    end
end

@testset "V11 cross-container XYZ synchronization" begin
    U=MRIRecoUI
    R,O=U.SiemensReader,U.OutputWriter
    mktempdir() do tmp
        dir=realpath(tmp)
        path(name)=joinpath(dir,name)
        signal=reshape(ComplexF32.(1:160,160:-1:1),16,5,2)
        xyz=Float32[0.34sin(i*d+j) for d in 1:3,i in 1:16,j in 1:5]
        for (key,a) in (("signal",signal),("nodes",xyz))
            O.npy(path(key*".npy"),a)
            R.Z.ZipWriter(path(key*".npz")) do z
                R.Z.zip_writefile(z,"renamed.npy",read(path(key*".npy")))
            end
            O.JLD2.jldsave(path(key*".jld2");renamed=a)
            volume_mat5(path(key*".mat"),"renamed",a)
        end
        open(path("signal.csv"),"w") do io
            println(io,"sample,profile,channel,real,imag")
            for idx in reverse(CartesianIndices(signal))
                z=signal[idx]
                println(io,join((Tuple(idx)...,real(z),imag(z)),","))
            end
        end
        open(path("nodes.csv"),"w") do io
            println(io,"profile,sample,kx,ky,kz")
            for j in 1:5,i in 1:16
                println(io,join((j,i,xyz[:,i,j]...),","))
            end
        end
        formats=("npy","npz","mat","jld2","csv")
        stamp(p)=string(U.stamp(stat(p)))
        for sf in formats, tf in formats
            @testset "$sf / $tf" begin
                p,t=path("signal."*sf),path("nodes."*tf)
                out=path("pair-$sf-$tf.mrd")
                req=Dict("kind"=>"K-space","dataset"=>1,"path"=>p,"stamp"=>stamp(p),"out"=>out,
                    "depth"=>"12","options"=>split("xyz spc 16 5 2 16 20 160 200 60 2 63860000"),
                    "trajectory"=>Dict("path"=>t,"stamp"=>stamp(t),"options"=>["cycles/pixel","auto","xyz+++",""]))
                U.ArrayReader.ingest(req)
                b=U.MRDReader.inspect(read(out);consume=(rows,m,plans)->
                    U.MRDReader.volume_block(rows,m,only(plans);unit="cycles/pixel"))
                @test b.signal==reshape(signal,:,2)
                @test all(j->U.Volume3D.coordinates(b,j)==xyz[:,:,j],1:5)
                @test b.geometry.grid==(16,20,12)
            end
        end
        @info "V11 scratch bytes for 25 MRDs and ten inputs" sum(filesize,readdir(dir;join=true))
    end
end
