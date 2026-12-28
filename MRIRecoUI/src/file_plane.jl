# Loaded alongside MRDReader and Phantom only in a worker or numerical tests.
function file_plane(bytes, key, dims, stage=identity; channels=1,prepare=false)
    grid = length(dims)==2 ? (dims...,1) : dims
    nx,ny,nz = grid
    stage("validate")
    function assemble(rows, summary, plans)
        options = summary.preparation.options
        group = findfirst(o -> o.key == key,options)
        isnothing(group) && error("Missing group")
        isnothing(options[group].block) || error("Unsupported group")
        Tuple(summary.grid) == grid || error("Changed grid")
        options[group].preview.channels == channels || error("Changed channel count")
        stage("placement")
        k = Array{ComplexF32}(undef,grid...,channels)
        for line in plans[group]
            signal = reshape(reinterpret(ComplexF32,vec(rows[line.index].data)),:,channels)
            samples = range(line.start; step=line.step, length=line.width)
            @views k[:,line.y+1,line.z+1,:] .= signal[samples,:]
        end
        k, Tuple(Float64.(summary.fov))
    end
    k, fov = isempty(bytes) ? MRDReader.inspect_example(consume=assemble) :
                             MRDReader.inspect(bytes; consume=assemble)
    cartesian_image(k,fov,stage;prepare)
end

function cartesian_image(k,fov,stage;prepare=false,mask=nothing)
    nx,ny,nz,channels=size(k)
    grid=(nx,ny,nz)
    M = Phantom.MRIReco
    tr = nz==1 ? M.CartesianTrajectory(Float32,ny,nx) :
                 M.CartesianTrajectory3D(Float32,ny,nx; numSlices=nz)
    data = reshape([reshape(k,:,channels)],1,1,1)
    encodingSize = nz==1 ? (nx,ny) : grid
    acq = Phantom.RecoContract.acquisition(tr,data,encodingSize;fov)
    prepare && return (;acq,mask,fov,weights=nothing)
    stage("direct")
    gpu = Phantom.accelerator[]
    isnothing(gpu) || return Array(Phantom.RecoContract.gpu_direct(acq,gpu,stage))
    nz==channels==1 && return Phantom.direct_stack(acq)
    image = Phantom.RecoContract.native_direct(acq)
    size(image)==(nx,ny,nz,1,channels,1) && all(isfinite,image) ||
        error("Unexpected direct output")
    channels==1 && maximum(abs,image)>0 && return reshape(image,grid)
    channels>1 || error("No signal")
    ChannelImages.pack(image,stage)
end
