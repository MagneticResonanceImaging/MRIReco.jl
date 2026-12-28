using MRIFiles, MRIReco, LinearAlgebra

"""
Convert one private file and compare all three full reconstructions with
the native Siemens path. Keep the HDF5 destination in private storage.
Pass the same verified geometry to both paths for a non-Cartesian scan.
"""
function compare_siemens_mrd(input, output; measurement=nothing, trajectory=:auto,
                             encodedSize=nothing, encodedFOV=nothing, frequency_Hz=nothing)
    src, dest = SiemensFile(input), ISMRMRDFile(output)
    opts = (; measurement, trajectory, encodedSize, encodedFOV)
    seconds = @elapsed report = convertSiemensToMRD(src, dest; opts..., frequency_Hz=frequency_Hz)
    native = AcquisitionData(RawAcquisitionData(src; opts...))
    converted = AcquisitionData(dest)
    @assert encodingSize(native) == encodingSize(converted)
    @assert native.kdata == converted.kdata
    @assert kspaceNodes(MRIReco.trajectory(native)) == kspaceNodes(MRIReco.trajectory(converted))
    maps = coilMapsFromDirect(native)
    function reconstruct(a, method)
        method === :rss && return parent(reconstruction(a, :rss))
        parent(reconstruction(a, method; senseMaps=maps, iterations=method === :sense ? 6 : 4,
                               iterationsCG=3, iterationsTV=5))
    end
    errors = Dict{Symbol,Float64}()
    for method in (:rss, :sense, :cs)
        reference = reconstruct(native, method)
        image = reconstruct(converted, method)
        errors[method] = norm(image-reference)/norm(reference)
        @assert errors[method] < 1e-4
    end
    (; report, seconds, errors)
end
