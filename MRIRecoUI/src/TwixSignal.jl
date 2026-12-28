"""Bridge for unprocessed VD/VE receiver data. Offset units are bytes."""
module TwixSignal
import MRITwixTools

function select_image(path, offsets)
    raids = MRITwixTools.read_twix(String(path); verbose=false, bReadHeader=false,
        disableReflect=true, removeOS=false, regrid=false, doAverage=false,
        averageReps=false, averageSets=false, ignoreROoffcenter=true)
    scans = raids isa AbstractVector ? raids : (raids,)
    # Pulseq may repeat a line counter for every spoke. Match physical scans.
    candidates = [s.image for s in scans if hasproperty(s,:image) &&
                  s.image.meta.memPos == offsets]
    length(candidates)==1 || throw(ArgumentError("Twix acquisition order differs from the verified RAID index"))
    only(candidates)
end

function decode(image, offsets, shape)
    isempty(offsets) && throw(ArgumentError("Empty Twix block"))
    positions = image.meta.memPos
    for pos in offsets
        i = searchsortedfirst(positions,pos)
        i<=length(positions) && positions[i]==pos || throw(ArgumentError("Unknown Twix offset"))
    end
    # readData is the block implementation behind unsorted in 0.1.1. All
    # position-dependent corrections are disabled. Never sort by line or average.
    a = MRITwixTools.readData(image,collect(Int64,offsets))
    size(a)==(shape...,length(offsets)) && all(isfinite,a) ||
        throw(ArgumentError("Invalid Twix block shape or samples"))
    a
end
end
