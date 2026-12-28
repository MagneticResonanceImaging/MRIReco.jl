using Test, MRIReco, MRIFiles, LinearAlgebra, Random
using MRIReco.FFTW

# Keep a common calibration and deterministic solver initialization on both paths.
function check_siemens_roundtrip(src, expected_size, channels; freq=nothing, opts...)
    mktempdir() do dir
        dst = ISMRMRDFile(joinpath(dir, "converted.mrd"))
        report = convertSiemensToMRD(src, dst; frequency_Hz=freq, opts...)
        @test report.reader == :twix
        @test report.channels == channels
        @test report.grid == expected_size
        reference = AcquisitionData(RawAcquisitionData(src; reader=:native, opts...))
        restored = AcquisitionData(dst)
        @test encodingSize(reference) == encodingSize(restored)
        @test reference.kdata == restored.kdata
        @test kspaceNodes(trajectory(reference)) == kspaceNodes(trajectory(restored))
        maps = coilMapsFromDirect(reference)
        function image(data, method)
            Random.seed!(418)
            method == :rss && return parent(reconstruction(data, :rss))
            parent(reconstruction(data, method; senseMaps=maps,
                iterations=method == :sense ? 6 : 4, iterationsCG=3, iterationsTV=5))
        end
        @testset "$method" for method in (:rss, :sense, :cs)
            a = image(reference, method)
            b = image(restored, method)
            @test size(a) == size(b) == (expected_size..., 1, 1, 1)
            @test all(isfinite, a) && norm(a) > 0
            @test all(isfinite, b) && norm(b) > 0
            error = norm(b-a) / norm(a)
            @info "Siemens MRD round trip" method expected_size error
            @test error < 1e-4
        end
    end
end
