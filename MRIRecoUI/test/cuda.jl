# Optional hardware integration tests. No fallback is allowed in this process.
using Test, MRIRecoUI
push!(LOAD_PATH,joinpath(pkgdir(MRIRecoUI),"cuda"))
include("../cuda/direct.jl")
CUDADirect.CUDA.functional() || error("A working CUDA device is required")
CUDADirect.CUDA.allowscalar(false)
for file in ("phantom","mrd_reader","coils","file_plane","radial_plane")
    MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end
include("multichannel_fixture.jl")

function compare_devices(f;tol=2f-6)
    backend = MRIRecoUI.Phantom.accelerator
    try
        backend[] = nothing
        reference = f()
        backend[] = CUDADirect
        actual = f()
        @test size(actual)==size(reference)
        @test all(isfinite,actual)
        @test maximum(abs,actual-reference) <= tol*maximum(abs,reference)
    finally
        backend[] = nothing
    end
end

@testset "CUDA direct reconstruction" begin
    compare_devices(() -> MRIRecoUI.Phantom.reconstruct_stack().volume)
    compare_devices(() -> MRIRecoUI.Coils.reconstruct(128,128,8);tol=5f-5)
    mktempdir() do dir
        path = joinpath(dir,"synthetic.mrd")
        for (nz,c) in ((1,1),(1,15),(1,21),(4,1),(5,2))
            grid = (32,24,nz)
            multichannel_fixture(path;grid,channels=c)
            bytes = read(path)
            compare_devices(() -> MRIRecoUI.file_plane(bytes,(0,0,0),grid;channels=c))
        end
    end
    nodes = Float32[r*cos(a) for r in range(0,0.45;length=32),a in range(0,6;length=48)]
    xy = cat(nodes, Float32[r*sin(a) for r in range(0,0.45;length=32),a in range(0,6;length=48)];dims=3)
    xy = permutedims(xy,(3,1,2))
    t = MRIRecoUI.MRDReader.sampling_report(xy,2.0,"embedded";normalized=true)
    t = MRIRecoUI.MRDReader.radial_report(t,(32,32,1),3)
    signal = ComplexF32[cis(i/32+c) for i in 1:32*48,c in 1:3]
    compare_devices(() -> MRIRecoUI.radial_direct(signal,xy,t,(32,32),(160.,160.,5.));tol=5f-4)
end
