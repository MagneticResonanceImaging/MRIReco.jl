using MRIReco, MRIFiles

"""Read a single Cartesian 3D series and keep the encoded (oversampled) grid."""
function t1_acquisition(path; measurement=nothing)
    raw = RawAcquisitionData(SiemensFile(path); measurement=measurement)
    raw.params["encodedSize"][3] > 1 || error("Expected 3D encoding")
    AcquisitionData(raw)
end

if abspath(PROGRAM_FILE) == @__FILE__
    acq = t1_acquisition(ARGS[1]; measurement=length(ARGS)>1 ? parse(Int,ARGS[2]) : nothing)
    image = reconstruction(acq, Dict{Symbol,Any}(:reco => "direct"))
    @show size(image) maximum(abs,image)
end
