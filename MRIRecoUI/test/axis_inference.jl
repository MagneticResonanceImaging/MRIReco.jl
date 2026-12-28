using Test, MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"),
                   (:OutputWriter,"output_writer"),(:ProbeCatalog,"probe_catalog"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
@testset "V03 axis evidence and reversible mapping" begin
    A=MRIRecoUI.AxisInference
    P=MRIRecoUI.ProbeCatalog
    entry(g,i)=Dict("hint"=>Dict("group"=>g),"index"=>i,"label"=>"Array $i")
    rows=[entry(2,1),entry(3,2)]
    @test A.compatible_groups(entry(2,1),rows,"#1")
    @test !A.compatible_groups(entry(2,1),rows,"#2")
    @test !A.compatible_groups(entry(2,1),rows,"")
    for n in (1,6,15,21)
        choices=A.mappings((n,1572,500))
        @test filter(x->occursin('c',x),choices)==["csp","cps"]
        @test A.describe((n,1572,500);axes="channel, profile, sample").axes=="cps"
    end
    @test length(A.mappings((32,32,32)))==12
    @test A.describe((32,32,32)).axes==""
    @test A.describe((500,1572,15);axes="cps").conflict
    @test A.describe((2,3);units="private").conflict
    @test A.describe((2,3)).unit==""
    @test A.describe((2,3);units="rad/voxel").unit=="rad/pixel"
    @test A.mappings((500,1572,3);signal=false)==["spd","psd"]
    @test_throws ArgumentError A.permutation("sss","spc")
    for order in A.SIGNAL[4]
        p=A.permutation(order,"spzc")
        x=reshape(1:120,2,3,4,5)
        @test permutedims(permutedims(x,p.forward),p.inverse)==x
    end
    mktempdir() do root
        inspect(path)=P.inspect(path,string(MRIRecoUI.stamp(stat(path))))
        path=joinpath(root,"input.h5")
        H=P.H
        H.h5open(path,"w") do f
            f["signal"]=ones(ComplexF32,6,20,50)
            f["nodes"]=ones(Float32,50,20,2)
            H.attributes(f["signal"])["axes"]="cps"
            H.attributes(f["nodes"])["axes"]="sample,profile,component"
            H.attributes(f["nodes"])["units"]="cycles/m"
            H.attributes(f["nodes"])["group"]=4
        end
        info=inspect(path)
        @test only(info.signal).hint.axes=="cps"
        t=only(info.nodes).hint
        @test t.axes=="spd" && t.unit=="cycles/m" && t.group==4
        O=MRIRecoUI.OutputWriter
        Z=P.R.Z
        raw=joinpath(root,"arr.npy")
        O.npy(raw,ones(Float32,2,64,8))
        archive=joinpath(root,"array.npz")
        Z.ZipWriter(archive) do z
            Z.zip_writefile(z,"nodes__dsp__rad_m.npy",read(raw))
        end
        t=only(inspect(archive).nodes).hint
        @test t.axes=="dsp" && t.unit=="rad/m"
        table=joinpath(root,"data.csv")
        write(table,"channel,profile,sample,real,imag\n1,1,1,0,1\n1,1,2,1,0\n")
        @test only(inspect(table).signal).hint.axes=="spc"
    end
end
