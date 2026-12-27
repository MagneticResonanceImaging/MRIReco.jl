using MRIReco, MRIFiles

"""Reconstruct one fully sampled Cartesian 2D GRE image and crop readout oversampling."""
function gre_image(path; measurement=nothing)
    raw = RawAcquisitionData(SiemensFile(path); measurement=measurement)
    nx,ny,nz = raw.params["encodedSize"]
    nz==1 && length(raw.profiles)==ny || error("Expected one complete Cartesian plane")
    base = inspect_gre_resolution(path,measurement)
    0 < base <= nx || error("Invalid base resolution")
    acq = AcquisitionData(raw)
    rss = parent(reconstruction(acq,:rss))
    start = (nx-base)÷2+1
    rss[start:start+base-1,:,1,1,1,1]
end

function inspect_gre_resolution(path,measurement)
    scan = readRawSiemens(SiemensFile(path);measurement=measurement,profiles=1:1)
    Int(scan.metadata.fields["sKSpace.lBaseResolution"])
end

if abspath(PROGRAM_FILE)==@__FILE__
    img = gre_image(ARGS[1])
    @show size(img) maximum(img)
end
