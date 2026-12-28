# Single-group 3D encoding boundary. Sampling-specific code supplies the density.
module VolumeAdjoint
import MRIReco as M
import Random
using ..ChannelImages
const BUDGET=1024^3

# Include resident channels, output copies, oversampled FFT buffers and interpolation data.
function plan(grid,n,nc;budget=BUDGET)
    length(grid)==3 && all(x->8<=x<=512 && iseven(x),grid) && 1<=nc<=64 && 1<=n<=4_000_000 ||
        return (;bytes=0,block=:size)
    vox=prod(grid)
    bytes=vox*(384+24*(nc+1))+n*(1024+16nc)+64*1024^2
    (;bytes,block=bytes>budget ? :memory : nothing)
end

function full_density(weights,n,convention)
    weights isa AbstractVector && length(weights)==n &&
        all(x->isreal(x) && isfinite(x) && real(x)>0,weights) ||
        throw(ArgumentError("Expected one positive weight per ADC sample."))
    convention in (:full,:sqrt) || throw(ArgumentError("Specify full or square-root density."))
    w = weights isa Vector{Float32} ? weights : Float32.(real.(weights))
    dcf = convention==:sqrt ? w.^2 : w
    all(x->isfinite(x) && x>0,dcf) || throw(ArgumentError("Invalid full density."))
    dcf
end

function synthetic_signal(op,source,c,grid,D,rng,noise)
    x=source(c)
    size(x)==grid || error("Unexpected simulation grid.")
    signal=op*vec(D===Array ? x : D(x))
    if noise>0
        perturbation=randn(rng,ComplexF32,length(signal))
        signal .+= Float32(noise/100)*sqrt(sum(abs2,signal)/length(signal)).*D(perturbation)
    end
    signal
end

# Replay the exact guided forward model, including seeded channel noise.
function simulate!(data,acq,source,gpu,noise,seed)
    D=isnothing(gpu) ? Array : gpu.C
    grid=M.encodingSize(acq)
    S=typeof(D{ComplexF32}(undef,0))
    op=only(M.encodingOps_simple(acq,grid;slice=1,S,oversamplingFactor=2.0,kernelSize=3))
    rng=Random.Xoshiro(seed)
    for c in axes(data,2)
        data[:,c]=Array(synthetic_signal(op,source,c,grid,D,rng,noise))
    end
    copyto!(only(acq.kdata),data)
end

function reconstruct(acq,weights;convention,gpu=nothing,stage=identity,source=nothing,trace=identity,noise=0,seed=1)
    grid=M.encodingSize(acq)
    tr=M.trajectory(acq)
    M.numContrasts(acq)==M.numRepetitions(acq)==M.numSlices(acq)==1 &&
        length(grid)==3 && !M.isCartesian(tr) && !M.isCircular(tr) ||
        throw(ArgumentError("Select one non-Cartesian 3D group without a shutter."))
    n=size(M.kspaceNodes(tr),2)
    nc=M.numChannels(acq)
    estimate=plan(grid,n,nc)
    isnothing(estimate.block) || error("Unsupported volume size or memory budget.")
    host=M.multiCoilData(acq,1,1)
    length(host)==n*nc && eltype(host)==ComplexF32 || error("Check the 3D signal layout.")
    native=convention==:device_full
    full=native ? weights : full_density(weights,n,convention)
    device=!isnothing(gpu)
    device && gpu.CUDA.free_memory()<=estimate.bytes && error("Insufficient device memory")
    D=device ? gpu.C : Array
    S=typeof(D{ComplexF32}(undef,0))
    op=only(M.encodingOps_simple(acq,grid;slice=1,S,oversamplingFactor=2.0,kernelSize=3))
    if native
        device && full isa D && size(full)==(n,) && all(isfinite,full) &&
            minimum(real.(full))>0 && all(isreal,full) || error("Invalid device density")
        trace(:device_density)
    end
    w=device && !native ? D(full) : full
    device && !native && trace(:density_upload)
    signals=if isnothing(source)
        device && trace(:signal_upload)
        reshape(device ? D(host) : host,n,nc)
    end
    output=D{ComplexF32}(undef,grid...,1,nc+(nc>1),1)
    storage=reshape(output,prod(grid),:)
    stage("adjoint")
    rng=Random.Xoshiro(seed)
    for c in 1:nc
        signal=if isnothing(source)
            view(signals,:,c)
        else
            device && trace(:source_upload)
            synthetic_signal(op,source,c,grid,D,rng,noise)
        end
        image=adjoint(op)*(w.*signal)
        image isa D || error("Unexpected device conversion")
        copyto!(view(storage,:,c+(nc>1)),image)
    end
    packed=ChannelImages.finish!(output,stage;combine=nc>1)
    packed isa D && all(isfinite,packed) && maximum(abs,packed)>0 || error("Empty or invalid result")
    device && trace(:result_download)
    device ? Array(packed) : packed
end
end
