# Loaded only in the scientific worker and numerical tests.
module Coils
import MRIReco, FFTW
using ..Phantom: object, accelerator, RecoContract

using ..ChannelImages: plane_rss
rss(a) = plane_rss(a)

function working_bytes(nx,ny,c)
    2 <= nx <= 1024 && 2 <= ny <= 1024 && 1 <= c <= 64 ||
        throw(ArgumentError("Unsupported coil dimensions"))
    # Input, FFT, direct images, maps, packed output and workspace allowance.
    bytes = nx*ny*(12c+8)*sizeof(ComplexF32)
    bytes <= 256*1024^2 || throw(ArgumentError("Coil memory budget exceeded"))
    bytes
end

function training(nx,ny,c)
    working_bytes(nx,ny,c)
    x = range(-1+1/nx,1-1/nx; length=nx)
    y = range(-1+1/ny,1-1/ny; length=ny)
    source = [object(u,v) for u in x, v in y]
    function receive(u,v,j)
        a = 2pi*(j-1)/c
        r2 = (u-1.05cos(a))^2 + (v-1.05sin(a))^2
        ComplexF32(cis(a+0.9*(v*cos(a)-u*sin(a))) / (0.35+r2))
    end
    truth = [receive(u,v,j) for u in x, v in y, j in 1:c]
    truth ./= rss(truth)
    axes = (1,2)
    input = isnothing(accelerator[]) ? source .* truth : accelerator[].C(source) .* accelerator[].C(truth)
    k = Array(FFTW.fftshift(FFTW.fft(FFTW.ifftshift(input,axes),axes),axes))
    tr = MRIReco.CartesianTrajectory(Float32,ny,nx)
    data = reshape([reshape(k,:,c)],1,1,1)
    acq = RecoContract.acquisition(tr,data,(nx,ny); fov=(200.,200.,1.))
    (; acq,source,truth,k)
end

# Match the fork's four passes of separable smoothing with replicated edges.
function estimate(images)
    maps = copy(images)
    tmp = similar(maps)
    for _ in 1:4, axis in 1:2
        step = CartesianIndex(axis==1 ? 1 : 0,axis==2 ? 1 : 0,0)
        for i in CartesianIndices(maps)
            left = i[axis]==1 ? i : i-step
            right = i[axis]==size(maps,axis) ? i : i+step
            tmp[i] = 0.25f0*(maps[left]+2maps[i]+maps[right])
        end
        copyto!(maps,tmp)
    end
    norm = rss(maps)
    peak = maximum(norm)
    isfinite(peak) && peak>0 || throw(ArgumentError("No calibration signal"))
    maps .= ifelse.(norm .> 0.01f0*peak, maps ./ max.(norm,floatmin(Float32)), 0f0)
    maps
end

function direct(acq)
    nx,ny = MRIReco.encodingSize(acq)
    c = MRIReco.numChannels(acq)
    working_bytes(nx,ny,c)
    length(MRIReco.encodingSize(acq))==2 && MRIReco.numSlices(acq)==1 &&
        MRIReco.numContrasts(acq)==MRIReco.numRepetitions(acq)==1 &&
        MRIReco.isCartesian(MRIReco.trajectory(acq)) && acq.subsampleIndices[1]==1:nx*ny ||
        throw(ArgumentError("Expected one complete Cartesian plane"))
    img = RecoContract.native_direct(acq)
    size(img)==(nx,ny,1,1,c,1) && all(isfinite,img) || error("Invalid coil output")
    reshape(img,nx,ny,c)
end

function validate_maps(maps,ids,images)
    size(maps)==size(images) && ids==collect(1:size(images,3)) &&
        eltype(maps)==ComplexF32 && all(isfinite,maps) || error("Incompatible sensitivity grid or channels")
    norm = rss(maps)
    signal = rss(images)
    support = signal .> 0.01f0*maximum(signal)
    any(support) && all(abs.(norm[support] .- 1) .< 1f-3) || error("Invalid map support")
    all(x->x==0 || abs(x-1)<1f-3,norm) || error("Unnormalized maps")
    # Projection onto the declared basis must explain the known training data,
    # even when the entire coil vector has an arbitrary common phase.
    combined = sum(conj.(maps).*images;dims=3)
    residual = rss(images .- maps.*combined)
    maximum(residual[support] ./ signal[support]) < 0.05 || error("Inconsistent coil basis")
    maps
end

function reconstruct(nx,ny,c,stage=identity; imported=nothing)
    stage("array")
    fixture = training(nx,ny,c)
    stage("direct")
    gpu = accelerator[]
    images = isnothing(gpu) ? direct(fixture.acq) : RecoContract.gpu_direct(fixture.acq,gpu,stage;combine=false)
    stage("combine")
    combined = rss(images)
    stage("maps")
    maps = isnothing(gpu) ? estimate(images) : gpu.estimate(images)
    reference = isnothing(imported) ? fixture.truth : validate_maps(imported.maps,imported.ids,Array(images))
    # Plane 1 is real RSS, followed by signal, estimate and comparison blocks.
    cat(Array(combined),Array(images),Array(maps),reference; dims=3)
end
end
