using Test, MRIRecoUI
if !isdefined(MRIRecoUI,:SiemensReader)
    MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","siemens_reader.jl"))
    include("siemens_fixture.jl")
    include("trajectory_fixture.jl")
end
if !isdefined(MRIRecoUI,:OutputWriter)
    MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","output_writer.jl"))
end

@testset "T01–T03 external coordinates" begin
    U = MRIRecoUI
    R = U.SiemensReader
    O = U.OutputWriter
    Z = R.Z
    mktempdir() do dir
        path(name) = joinpath(realpath(dir),name)
        dat = path("anonymous.dat")
        synthetic_raid(dat;planar=true,pulseq=true)
        d = open(R.inspect,dat).detail
        @test d.conversion.block=="trajectory"
        trajectory_fixture(dat;grid=16)
        csv = dat*".1.trajectory.csv"
        reference = R.read_trajectory(IOBuffer(read(csv)),d,Dict()).nodes
        coords = zeros(Float32,2,4,2)
        coords[1,:,1] .= coords[2,:,2] .= Float32[0,2,5,9]
        opt(layout="dsp";unit="cycles/m",keys="",order="xy") =
            ["nominal",unit,layout,order,"16","16","160","160","5",keys,"confirmed"]
        npy(x) = (O.npy(path("matrix.npy"),x);read(path("matrix.npy")))
        load(a,ext=".npy",options=opt()) = R.import_nodes(a,ext,d,options).nodes
        for order in ("dsp","dps","sdp","spd","pds","psd")
            perm = Tuple(findfirst(==(k),"dsp") for k in order)
            @test load(npy(permutedims(coords,perm)),".npy",opt(order)) == reference
        end
        @test_throws R.Rejected load(npy(coords),".npy",opt("auto"))
        @test load(npy(reshape(coords,2,:)),".npy",opt("sample"))==reference
        @test load(npy(permutedims(reshape(permutedims(coords,(1,3,2)),2,:))),".npy",opt("profile"))==reference
        @test load(npy(reverse(coords;dims=1)),".npy",opt(order="yx"))==reference
        @test load(npy(coords),".npy",opt(order="xy-+"))==reference .* [-1,1]
        @test load(npy(reverse(coords;dims=1)),".npy",opt(order="yx+-"))==reference .* [1,-1]
        @test_throws R.Rejected load(npy(coords),".npy",opt(order="xy*+"))
        @test load(npy(copy(reference)),".npy",opt(unit="cycles/pixel"))==reference
        @test load(npy(Float32.(coords .* (2pi))),".npy",opt(unit="rad/m"))≈reference
        @test_throws R.Rejected load(npy(coords),".npy",opt(unit="cycles/pixel"))
        @test_throws R.Rejected load(npy(zeros(Float32,2,4,3)))
        bad=copy(coords)
        bad[1,1,1]=NaN
        @test_throws R.Rejected load(npy(bad))
        @test_throws R.Rejected load(npy(coords)[1:end-1])
        @test_throws R.Rejected load(npy(zeros(Float32,2,4,2)))
        @test_throws R.Rejected R.selected_keys(["kx","ky","x","y"],String[])
        rows = ["$p,$(coords[2,i,p]),$i,$(coords[1,i,p])" for p in 1:2 for i in 1:4]
        plain = "profile,ky,sample,kx\n"*join(rows,"\n")
        @test load(collect(codeunits(plain)),".csv",opt("sample"))==reference
        @test_throws R.Rejected load(collect(codeunits(replace(plain,"1,0.0,1,"=>"2,0.0,1,"))),".csv")
        O.JLD2.jldsave(path("test.jld2");kx=coords[1,:,:],ky=coords[2,:,:])
        @test load(read(path("test.jld2")),".jld2",opt("auto"))==reference
        function archive(dt)
            Z.ZipWriter(path("test.npz")) do z
                for (i,name) in enumerate(("ktraj_adc_x","ktraj_adc_y"))
                    Z.zip_writefile(z,name*".npy",npy(vec(coords[i,:,:])))
                end
                Z.zip_writefile(z,"t_adc.npy",npy(Float32.(collect(0:7).*dt)))
            end
            read(path("test.npz"))
        end
        @test load(archive(2e-6),".npz",opt("sample"))==reference
        @test load(archive(2e-6),".npz",opt("sample";keys="#1,#2"))==reference
        @test length(R.trajectory_catalog(archive(2e-6),".npz"))==3
        @test length(R.trajectory_catalog(read(path("test.jld2")),".jld2"))==2
        @test_throws R.Rejected load(archive(3e-6),".npz",opt("sample"))
        O.npy(path("matrix.npy"),coords)
        candidate=U.trajectory_candidate([path("matrix.npy")])
        payload=U.trajectory_payload((;candidate.path,candidate.sig,options=opt()))
        req=U.JSON.parse(U.JSON.json(payload))
        binding=open(io->R.bound_trajectory(io,dat,d,req),dat)
        @test binding.nodes==reference
        request=Dict("path"=>dat,"signature"=>string(U.checked_stamp(dir,dat)),
                     "measurement"=>1,"trajectory"=>req)
        O.export_coordinates(dir,request,R)
        restored=load(read(path("trajectory.jld2")),".jld2",opt(unit="cycles/pixel",keys="nodes"))
        @test restored==reference
        @test !haskey(O.JLD2.load(path("trajectory.jld2")),"t_adc")
        write(path("timed.npz"),archive(2e-6))
        timed=path("timed.npz")
        request["trajectory"]=Dict("path"=>timed,"stamp"=>string(U.checked_stamp(dir,timed)),
                                    "options"=>opt("sample"))
        O.export_coordinates(mkdir(path("timed")),request,R)
        replay=R.import_nodes(read(path("timed/trajectory.jld2")),".jld2",d,opt(unit="cycles/pixel"))
        @test replay.nodes==reference
        @test replay.adc==Float64.(Float32.(collect(0:7).*2e-6))
        @test isnothing(binding.detail.trajectory.radialBlock)
        @test !occursin(dir,U.JSON.json(binding.detail))
        open(dat) do io
            R.convertSiemensToMRD(io,binding.detail,path("result.mrd"),63860000;nodes=binding.nodes)
        end
        raw=R.MRIBase.RawAcquisitionData(R.MRIFiles.ISMRMRDFile(path("result.mrd")))
        @test all(raw.profiles[i].traj==reference[:,:,i] for i in 1:2)
        write(path("matrix.npy"),"changed")
        @test_throws R.Rejected open(io->R.bound_trajectory(io,dat,d,req),dat)
        synthetic_raid(dat;planar=true)
        @test open(R.inspect,dat).detail.conversion.block!="trajectory"
    end
end

@testset "T04 profile and series review" begin
    U=MRIRecoUI
    R=U.SiemensReader
    nodes=zeros(Float32,2,1024,1)
    nodes[1,:,1].=1:1024
    rows=R.profile_review(nodes,ones(ComplexF32,1024,2)).traces
    @test length(rows)==512
    @test first(rows).i==1 && isnothing(first(rows).step)
    @test last(rows).i==1024 && last(rows).step==1 && last(rows).signal==1
    @test_throws R.Rejected R.profile_review(nodes,zeros(2,1))
    @test isnothing(U.series_fields(["TE","NaN","ms","1"]))
    @test isnothing(U.series_fields(["TR","-1","s","1"]))
    w=(;rows=[(;entry=(;id),kind="Siemens",number=i) for (i,id) in enumerate(["a","b"])],series=U.SeriesReview())
    m=(;candidate=(;path="",sig=1,preview=(;)))
    function bind(i,value;unit="ms",samples=4)
        t=Dict{String,Any}("radialBlock"=>nothing)
        d=Dict("trajectory"=>t,"number"=>2,"echoIDs"=>[0],"conversion"=>Dict("grid"=>[16,16],"fov"=>[140,140]),
               "samples"=>samples,"profiles"=>2,"dwell"=>1.7,"ids"=>[0,1])
        series=U.series_fields(["TE",value,unit,"1"])
        U.bind_review!(w,m,w.rows[i].entry,Dict("detail"=>d),(;series))
    end
    @test isnothing(bind(2,"2"))
    @test bind(1,"2")=="seriesOrder"
    @test bind(1,"1";unit="us")=="seriesUnits"
    @test bind(1,"1";samples=5)=="seriesGeometry"
    @test isnothing(bind(1,"1"))
    @test U.series_snapshot(w).shared
    @test getproperty.(U.series_snapshot(w).rows,:value)==[1,2]
end
