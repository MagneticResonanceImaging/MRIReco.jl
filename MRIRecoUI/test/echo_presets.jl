# Run against the integrated checkout. These references do not change the UI.
using Test, LinearAlgebra
include("../src/worker_bootstrap.jl")
for file in ("phantom","coils")
    MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1"
    use_cuda_environment()
    include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end

@testset "R07 bundled echo presets" begin
    M = MRIRecoUI.MRIReco
    grid = (32,24)
    f = MRIRecoUI.Coils.training(grid...,3)
    maps = reshape(f.truth,grid...,1,3)
    tr = M.trajectory(f.acq)
    function series(gains)
        data = [only(f.acq.kdata).*g for g in gains]
        M.AcquisitionData(fill(tr,length(gains)),reshape(data,:,1,1);encodingSize=grid)
    end
    gains = ComplexF32[1,0.5im,0.25]
    altered = copy(gains)
    altered[2] += 0.3f0
    for D in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (Array,CUDADirect.C) : (Array,))
        for preset in ("multiEcho","multiCoilMultiEcho","multiCoilMultiEchoSubspace")
            @testset "$preset on $D" begin
                subspace = endswith(preset,"Subspace")
                single = preset=="multiEcho"
                basis = fill(ComplexF32(1/sqrt(3)),3,1)
                options = single ? (;) : subspace ? (;senseMaps=maps,basis=D(basis)) : (;senseMaps=maps)
                function run(values)
                    path = joinpath(pkgdir(M),"reco_plans",preset*".toml")
                    plan = M.MRIRecoPlan(path;reconSize=grid,arrayType=D,solver=M.CGNR,
                        iterations=8,reg=M.L2Regularization(0f0),normalizeReg=M.NoNormalization(),
                        relTol=1f-5,options...)
                    result = Array(M.reconstruct(M.build(plan),series(values)))
                    @test size(result)==(grid...,1,subspace ? 1 : 3,single ? 3 : 1,1)
                    @test all(isfinite,result)
                    subspace ? reshape(reshape(result,:,1)*transpose(basis),grid...,3,1) :
                        reshape(result,grid...,3,:)
                end
                expected = reshape(f.source,grid...,1,1).*reshape(gains,1,1,3,1)
                if single
                    expected = expected .* reshape(f.truth,grid...,1,3)
                elseif subspace
                    expected = repeat(sum(expected;dims=3)./3,1,1,3,1)
                end
                base = run(gains)
                changed = run(altered)
                delta = norm(base-expected)/norm(expected)
                coupling = norm(changed[:,:,1,:]-base[:,:,1,:])/norm(f.source)
                @info "R07 preset" preset D delta coupling
                @test delta < 2e-5
                @test subspace ? isapprox(coupling,0.1;atol=2e-5) : coupling<2e-5
                flush(stdout)
            end
        end
    end
end
