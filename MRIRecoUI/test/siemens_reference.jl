# Optional checkout-only comparison against the audited Siemens branch snapshot.
# Load only the pinned four source files in a temporary directory and a test module.
using Test, MRIRecoUI
import MRIFiles
include("siemens_fixture.jl")
MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","mrd_reader.jl"))
MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","siemens_reader.jl"))
module Reference
using MRIFiles: MRIBase, MRIFile, ISMRMRDFile, save
using .MRIBase
using LinearAlgebra
end

mktempdir() do dir
    root = dirname(pkgdir(MRIRecoUI))
    for name in ("Siemens.jl","SiemensRaw.jl","Conversion.jl","Geometry.jl")
        blob = "698402e6c3399408c43911eda0062187cc6cfa7b:MRIFiles/src/Siemens/" * name
        write(joinpath(dir,name),read(`git -C $root show $blob`))
    end
    Base.include(Reference,joinpath(dir,"Siemens.jl"))
end

@testset "R01 Siemens branch comparison" begin
    R = MRIRecoUI.SiemensReader
    mktempdir() do d
        path = joinpath(d,"fixture.dat")
        for nc in (2,15,21)
            ids = collect(0:nc-1)
            synthetic_raid(path;channels=ids,partial=true,
                edit_header=x->x*"sTXSPEC.asNucleusInfo[0].lFrequency = 63860000\nPatient=PRIVATE_CANARY")
            ref = Reference.SiemensFile(path)
            raw = Reference.readRawSiemens(ref)
            detail = open(R.inspect,path).detail
            @test raw.channel_ids == detail.ids == ids
            a,b = joinpath(d,"ref-$nc.h5"),joinpath(d,"ui-$nc.h5")
            Reference.convertSiemensToMRD(ref,MRIFiles.ISMRMRDFile(a))
            open(io->R.convertSiemensToMRD(io,detail,b,nothing),path)
            x,y = map(p->R.RawAcquisitionData(MRIFiles.ISMRMRDFile(p)),(a,b))
            @test length(x.profiles)==length(y.profiles)
            @test all(p.data==q.data for (p,q) in zip(x.profiles,y.profiles))
            for k in ("encodedSize","encodedFOV","H1resonanceFrequency_Hz")
                @test x.params[k]==y.params[k]
            end
            @test !occursin("PRIVATE_CANARY",String(read(b)))
        end
        write(path,zeros(UInt8,8))
        @test_throws ArgumentError open(R.inspect,path)
        @test_throws ArgumentError Reference.inspectSiemens(Reference.SiemensFile(path))
    end
end
