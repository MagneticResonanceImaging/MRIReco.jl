# The scientific boundary takes a prepared acquisition, independent of its source.
function direct_stack(acq::MRIReco.AcquisitionData)
    dims = MRIReco.encodingSize(acq)
    length(dims) == 2 && MRIReco.numChannels(acq) == 1 &&
        MRIReco.numContrasts(acq) == MRIReco.numRepetitions(acq) == 1 ||
        throw(ArgumentError("Expected single-channel 2D slices with one contrast and repetition"))
    MRIReco.isCartesian(MRIReco.trajectory(acq)) &&
        acq.subsampleIndices[1] == 1:prod(dims) ||
        throw(ArgumentError("Expected a fully sampled Cartesian grid in acquisition order"))
    image = RecoContract.native_direct(acq)
    stack = reshape(Array(image), dims..., MRIReco.numSlices(acq))
    all(isfinite, stack) && maximum(abs, stack) > 0 || error("Invalid reconstruction")
    stack
end

function direct_plane(acq::MRIReco.AcquisitionData)
    MRIReco.numSlices(acq) == 1 || throw(ArgumentError("Expected one slice"))
    dropdims(direct_stack(acq); dims=3)
end
