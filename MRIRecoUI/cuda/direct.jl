# Loaded only by the isolated reconstruction worker.
module CUDADirect
import CUDA, MRIReco
using ..MRIRecoUI: ChannelImages
const B = MRIReco.MRIBase
const C = CUDA.CuArray

# Replicate boundary pixels, matching the practice sensitivity estimator.
function estimate(images)
    maps = images
    for _ in 1:4, axis in 1:2
        n = size(maps,axis)
        lo = C(max.(1,collect(1:n).-1))
        hi = C(min.(n,collect(1:n).+1))
        left = axis==1 ? maps[lo,:,:] : maps[:,lo,:]
        right = axis==1 ? maps[hi,:,:] : maps[:,hi,:]
        maps = @. 0.25f0*(left+2maps+right)
    end
    norm = ChannelImages.plane_rss(maps)
    peak = maximum(norm)
    isfinite(peak) && peak>0 || error("No calibration signal")
    @. ifelse(norm > 0.01f0*peak, maps/max(norm,floatmin(Float32)), ComplexF32(0))
end

function density(tr,dims)
    plan = B.plan_nfft(C,Float64.(B.kspaceNodes(tr)),dims;m=2,σ=2)
    w = B.sdc(plan;iters=10)
    w isa C && all(isfinite,w) && minimum(w)>0 || error("Invalid CUDA density")
    ComplexF32.(sqrt.(w)).^2
end

# Keep all channels resident through the shutter and coil reduction.
function direct(acq,stage; combine=true,trace=identity)
    dims = B.encodingSize(acq)
    tr = B.trajectory(acq)
    cart = B.isCartesian(tr)
    nc, ns = B.numChannels(acq), B.numSlices(acq)
    B.numContrasts(acq)==B.numRepetitions(acq)==1 &&
        (length(dims)==2 || (length(dims)==3 && ns==1 && cart)) ||
        error("Select a single supported acquisition group.")
    nz = length(dims)==2 ? ns : dims[3]
    reduce = combine && nc>1
    samples = length(B.multiCoilData(acq,1,1)) ÷ nc
    required = sizeof(ComplexF32)*(samples*(nc+!cart)+prod(dims)*(ns*(nc+reduce)+1))
    CUDA.free_memory()>required || error("Insufficient device memory")
    weights = cart ? ComplexF32(inv(sqrt(prod(dims))))^2 : density(tr,dims)
    if !cart
        trace(:device_density)
        stage("adjoint")
    end
    stack = C{ComplexF32}(undef,dims[1],dims[2],nz,1,nc+reduce,1)
    storage = reshape(stack,prod(dims),ns,:)
    S = typeof(C{ComplexF32}(undef,0))
    op = only(MRIReco.encodingOps_simple(acq,dims;slice=1,S))
    for s in 1:ns
        signals = reshape(C(B.multiCoilData(acq,1,s)),samples,nc)
        trace(:signal_upload)
        signals .*= weights
        for c in 1:nc
            image = adjoint(op)*view(signals,:,c)
            image isa C || error("Expected device image")
            copyto!(view(storage,:,s,c+reduce),image)
        end
    end
    if B.isCircular(tr)
        nx,ny = dims
        x = C(collect(1:nx))
        y = C(reshape(collect(1:ny),1,:))
        mask = @. (2x-nx)^2 + (2y-ny)^2 <= max(nx,ny)^2
        @views stack[:,:,:,:,1+reduce:end,:] .*= mask
        trace(:device_shutter)
    end
    packed = ChannelImages.finish!(stack,stage;combine=reduce)
    packed isa C && all(isfinite,packed) && maximum(abs,packed)>0 || error("Invalid CUDA reconstruction")
    packed
end
end
