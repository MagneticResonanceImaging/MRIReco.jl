using MRIReco, MRIFiles

"""Read a single Cartesian 3D series and keep the encoded (oversampled) grid."""
function t1_acquisition(path; measurement=nothing)
    raw = RawAcquisitionData(SiemensFile(path); measurement=measurement)
    raw.params["encodedSize"][3] > 1 || error("Expected 3D encoding")
    a = AcquisitionData(raw)
    # One gradient-echo readout per excitation. The encoded grid includes
    # the missing samples before an asymmetric readout.
    dt = first(raw.profiles).head.sample_time_us * 1f-6
    all(p -> p.head.sample_time_us == first(raw.profiles).head.sample_time_us,raw.profiles) ||
        error("Readout spacing varies across profiles")
    tr = trajectory(a)
    nx = encodingSize(a)[1]
    tr.times .= repeat(dt .* (0:nx-1),length(tr.times)÷nx)
    tr.TE = dt*(nx÷2)
    a
end

if abspath(PROGRAM_FILE) == @__FILE__
    acq = t1_acquisition(ARGS[1]; measurement=length(ARGS)>1 ? parse(Int,ARGS[2]) : nothing)
    image = reconstruction(acq, Dict{Symbol,Any}(:reco => "direct"))
    @show size(image) maximum(abs,image)
end
