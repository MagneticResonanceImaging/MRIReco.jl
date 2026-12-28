using Test, MRIRecoUI
isdefined(MRIRecoUI,:OutputWriter) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","output_writer.jl"))

@testset "Derived DICOM magnitude" begin
    D = MRIRecoUI.DerivedDICOM
    values = split("2 3 4 -5 0 0 10 1 0 0 0 1 0 RM verified")
    g = MRIRecoUI.JSON.parse(MRIRecoUI.JSON.json(D.geometry(values)))
    @test_throws ErrorException D.geometry(values[1:14])
    for (i,v) in [(1,"0"),(5,"NaN"),(8,"2"),(11,"1"),(14,"XX")]
        @test_throws ErrorException D.geometry([j==i ? v : s for (j,s) in enumerate(values)])
    end
    a = Float32[1 2 3;4 5 6]
    mktempdir() do dir
        @test_throws ErrorException D.export_series(dir,[a,a],g,"RSS";peak=[6])
        @test_throws ErrorException D.export_series(dir,[a,a],g,"RSS";peak=[6,6],times=[1,2])
        result=D.export_series(dir,[a,a/2],g,"RSS";peak=[6,3])
        @test result.slope ≈ [6,3]./65535
        bytes=read(joinpath(dir,"dicom","image-0002.dcm"))
        @test occursin(D.multi([0,0,10]),String(copy(bytes)))
        @test maximum(ltoh.(reinterpret(UInt16,bytes[end-11:end])))==65535
    end
    mktempdir() do dir
        @test_throws ErrorException D.export_series(dir,[a],g,"Direct";fov=[4,6])
        @test_throws ErrorException D.export_series(dir,[a,a],g,"RSS";times=[3,2])
        @test_throws ErrorException D.export_series(dir,[a,a],merge(Dict(g),Dict("step"=>0)),"Direct")
        info = D.export_series(dir,[a,a/2],g,"Direct";fov=[4,9])
        @test info.slope ≈ 6/65535
        zip = D.ZipArchives.ZipReader(read(joinpath(dir,"dicom.zip")))
        bytes = D.ZipArchives.zip_readentry(zip,"image-0002.dcm")
        @test bytes==read(joinpath(dir,"dicom","image-0002.dcm"))
        @test String(bytes[129:132])=="DICM"
        @test occursin(D.multi([0,0,5]),String(copy(bytes)))
        @test occursin(D.multi([3,2]),String(copy(bytes)))
        @test ltoh.(reinterpret(UInt16,bytes[end-11:end]))==trunc.(UInt16,vec(Float64.(a))/12*65535)
    end
    mktempdir() do dir
        meta = Dict{String,Any}("method"=>"Direct","depth"=>1,"dicom"=>g,"acquisition"=>Dict("fov"=>[4,9]))
        MRIRecoUI.OutputWriter.store(dir,"000",meta,reshape(complex.(a),2,3,1))
        @test meta["formats"]==["DICOM"]
        @test isfile(joinpath(dir,"Direct","dicom","image-0001.dcm"))
        @test !isfile(joinpath(dir,"Direct","dicom.zip"))
    end
end

@testset "Session-bound DICOM download" begin
    U=MRIRecoUI
    server=U.serve(open_browser=false,check_cuda=false)
    try
        mktempdir() do base
            root=realpath(base)
            folder=mkpath(joinpath(root,"test","Direct","dicom"))
            path=joinpath(folder,"image-0001.dcm")
            bytes=fill(UInt8(42),150000)
            write(path,bytes)
            U.remember_dicom!(server.workspace,root,"test","Direct")
            url=status(server).url
            fetchfile(auth)=U.HTTP.request("POST",url*"dicom/test",
                ["Origin"=>rstrip(url,'/'),"Authorization"=>"Bearer "*auth];
                proxy=nothing,retry=false,status_exception=false)
            @test fetchfile("invalid").status==403
            @test fetchfile(server.credential).body==bytes
            write(path,"changed")
            @test fetchfile(server.credential).status==410
        end
    finally
        close(server)
    end
end
