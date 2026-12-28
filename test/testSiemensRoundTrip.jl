include("siemensRoundTrip.jl")
include("../MRIFiles/test/syntheticSiemens.jl")

BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
@testset "Siemens to MRD to MRIReco" begin
    mktempdir() do dir
        path = joinpath(dir, "input.dat")
        freq = 123000000
        ids = [0:12; 18; 19]
        @testset "Cartesian 2D" begin
            src = synthetic_raid(path; planar=true)
            check_siemens_roundtrip(src, (4,2,1), 2; freq)
        end
        @testset "Cartesian 3D" begin
            src = synthetic_raid(path; channels=ids)
            check_siemens_roundtrip(src, (4,2,2), 15; freq)
        end
        @testset "Pulseq radial 2D" begin
            src = synthetic_raid(path; channels=ids, pulseq=true)
            nodes = siemensRadialNodes([0,pi/2,pi,3pi/2], [0,0.1,0.2,0.3])
            check_siemens_roundtrip(src, (16,16,1), 15; freq, trajectory=nodes,
                encodedSize=(16,16), encodedFOV=(140,140,10))
        end
    end
end
