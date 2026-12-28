# MRIReco order is x, y, z, contrast, channel, repetition. Only the fifth
# dimension is reduced. Keep all axes until the single-group viewer boundary.
module ChannelImages
import MRICoilSensitivities

function rss(images::AbstractArray{<:Complex,6})
    size(images,5)>0 || throw(ArgumentError("No receiver channels"))
    # mergeChannels materializes a power array for every channel on CUDA.
    # The device reduction fuses the magnitude square into the sum.
    # CuArray also subtypes DenseArray. Only dispatch host arrays and host
    # views to the library implementation.
    (images isa Array || parent(images) isa Array) && return MRICoilSensitivities.mergeChannels(images)
    sqrt.(sum(abs2,images;dims=5))
end

function plane_rss(images::AbstractArray{<:Complex,3})
    nx,ny,nc=size(images)
    reshape(rss(reshape(images,nx,ny,1,1,nc,1)),nx,ny)
end

function pack(images::AbstractArray{<:Complex,6},stage=identity)
    nx,ny,nz,ne,nc,nr=size(images)
    ne==nr==1 || throw(ArgumentError("Choose one contrast and repetition for display."))
    nc==1 && return reshape(images,nx,ny,nz)
    output=similar(images,nx,ny,nz,1,nc+1,1)
    @views copyto!(output[:,:,:,:,2:end,:],images)
    finish!(output,stage)
end

# Device and volume workers reserve the first contiguous z-stack before
# applying the adjoint so no second copy of the full channel stack is needed.
function finish!(output::AbstractArray{<:Complex,6},stage;combine=true)
    nx,ny,_,ne,nc,nr=size(output)
    ne==nr==1 || throw(ArgumentError("Choose one contrast and repetition for display."))
    if combine
        nc>=3 || throw(ArgumentError("Expected an RSS slot and at least two channels."))
        stage("combine")
        @views magnitude=rss(output[:,:,:,:,2:end,:])
        peak=maximum(magnitude)
        isfinite(peak) && peak>0 || error("Invalid combined signal")
        @views output[:,:,:,:,1:1,:] .= magnitude
    end
    reshape(output,nx,ny,:)
end
end
