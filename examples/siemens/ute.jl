using MRIReco, MRIFiles, NPZ

"""Read nominal Pulseq nodes in acquisition order. Assumes one 2D series."""
function ute_acquisition(path, npz; measurement=nothing, grid=(128,128),
                         fov=(140.0,140.0,10.0), normalization=:physical)
    z = npzread(npz)
    x,y = haskey(z,"ktraj_adc_x") ? (z["ktraj_adc_x"],z["ktraj_adc_y"]) : (z["x"],z["y"])
    count(>(1),size(x)) <= 1 && size(x)==size(y) || error("Expected matching ADC vectors")
    nodes = Float32.(permutedims(hcat(vec(x),vec(y))))
    if normalization == :physical
        # cycles/m times pixel size in m
        nodes .*= Float32[fov[1]/grid[1]/1000, fov[2]/grid[2]/1000]
    elseif normalization == :peak
        nodes ./= 2maximum(abs,nodes)
    else
        error("Unknown normalization")
    end
    raw = RawAcquisitionData(SiemensFile(path); measurement=measurement,
        trajectory=nodes, encodedSize=grid, encodedFOV=fov)
    AcquisitionData(raw)
end

if abspath(PROGRAM_FILE) == @__FILE__
    acq = ute_acquisition(ARGS[1],ARGS[2]; measurement=length(ARGS)>2 ? parse(Int,ARGS[3]) : nothing)
    image = reconstruction(acq, Dict{Symbol,Any}(:reco => "direct"))
    @show size(image) maximum(abs,image)
end
