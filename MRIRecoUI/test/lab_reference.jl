using Test, MRIRecoUI
import MRISimulation, MRISampling
isdefined(MRIRecoUI,:Phantom) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","phantom.jl"))

@testset "M18 native sampling and spin echo references" begin
    P=MRIRecoUI.Phantom
    for factor in (1,2,4,8)
        o=P.lab_options(["regular",string(factor),"0","42"])
        @test P.lab_lines(o)==collect(MRISampling.sample((128,),factor,"regular"))
    end
    for spacing in (5,12)
        o=P.lab_options(["regular","1","0","42",string(spacing),"60","1000","800"])
        sequence=MRISimulation.MESequence(T_echo=collect(1:5).*(spacing/1000))
        amplitudes=abs.(MRISimulation.echoAmplitudes(sequence,1000/o.t1,1000/o.t2))
        expected=amplitudes.*(-expm1(-o.tr/o.t1))
        images=P.reconstruct_stack(;lab=o).volume
        @test vec(maximum(abs,images;dims=(1,2)))≈expected rtol=1e-5
    end
end
