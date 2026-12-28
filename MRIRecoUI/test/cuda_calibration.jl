using MRIRecoUI, Test
for file in ("phantom","mrd_reader","coils","espirit")
    MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
push!(LOAD_PATH,joinpath(pkgdir(MRIRecoUI),"cuda"))
import CUDA
CUDA.functional() || error("CUDA required")
CUDA.allowscalar(false)
@testset "M12 CUDA" begin
    U = MRIRecoUI
    C = U.Calibration
    f = U.Coils.training(32,32,4)
    images = f.source .* f.truth
    solver = isdefined(CUDA,:cuSOLVER) ? CUDA.cuSOLVER : CUDA.CUSOLVER
    gpu(r;W=nothing) = C.calibrate(images,r;W,device=CUDA.CuArray,solver)
    a,b = C.calibrate(images,4),gpu(4)
    @test a.stats.support==b.stats.support
    @test a.stats.retained==b.stats.retained
    @test maximum(abs,abs.(a.maps)-abs.(b.maps))<2f-4
    @test maximum(abs,a.values-b.values)<2f-4
    @test sum(abs2,sum(conj.(b.maps).*images;dims=3))/sum(abs2,images)>0.99
    W = C.whitening(ComplexF64[2 im 0 0; -im 3 0 0;0 0 1 0;0 0 0 1],4)
    c = gpu(2;W)
    @test c.stats.energy ≈ C.calibrate(images,2;W).stats.energy atol=1f-5
    @test reshape(c.images,:,2) ≈ reshape(images,:,4)*c.basis
    @test all(isfinite,c.maps)
end
