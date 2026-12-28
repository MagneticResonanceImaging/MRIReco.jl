# Loaded by the isolated demo process and numerical tests only.
module Phantom
import FFTW, MRIReco
const accelerator = Ref{Any}(nothing)

# x increases to the right, y increases downwards. A bright fiducial sits
# outside the upper left rim. The linear phase makes conjugation detectable.
function object(x, y)
    ellipse(cx, cy, a, b) = ((x-cx)/a)^2 + ((y-cy)/b)^2 <= 1
    level = if ellipse(-0.66,-0.74,0.072,0.072)
        1.0
    elseif !ellipse(0,0,0.71,0.91)
        0.0
    elseif !ellipse(0,0,0.65,0.85)
        0.82
    elseif ellipse(-0.23,-0.22,0.18,0.34)
        0.13
    elseif ellipse(0.21,-0.16,0.14,0.28)
        0.24
    elseif ellipse(0.24,0.37,0.16,0.16)
        0.94
    elseif ellipse(-0.21,0.46,0.09,0.09)
        0.69
    else
        0.46
    end
    ComplexF32(level * cis(0.9x - 0.5y))
end

include("reconstruction_contract.jl")
include("sampling_lab.jl")

function reconstruct_stack(stage=identity, offsets=-2:2; lab=nothing)
    n = 128
    stage("phantom")
    axis = range(-1+1/n, 1-1/n; length=n)
    # A synthetic stack of independent 2D slices. Offset zero is the M03 image.
    function section(x,y,z)
        radius = 1 - 0.065z^2
        object((x - 0.04z)/radius, y/radius) * ComplexF32(cis(0.25z))
    end
    source = [section(x,y,z) for x in axis, y in axis, z in offsets]
    if !isnothing(lab) && hasproperty(lab,:spacing)
        # Five echoes share a single object and one global intensity scale.
        length(offsets)==5 || error("Expected five echo frames")
        recovery=-expm1(-lab.tr/lab.t1)
        source=[section(x,y,0)*Float32(recovery*exp(-echo*lab.spacing/lab.t2))
                for x in axis, y in axis, echo in 1:5]
    end
    stage("sampling")
    if !isnothing(lab) && lab.family in ("radial","spiral")
        return lab_noncart(source,lab,stage)
    end
    axes2d = (1,2)
    input = isnothing(accelerator[]) ? source : accelerator[].C(source)
    k = Array(FFTW.fftshift(FFTW.fft(FFTW.ifftshift(input, axes2d), axes2d), axes2d))
    if !isnothing(lab)
        lines=lab_lines(lab)
        acquired=lab_noise!(k[:,lines,:],lab)
        fill!(k,0)
        k[:,lines,:]=acquired
    end
    trajectory = MRIReco.CartesianTrajectory(Float32, n, n)
    data = [reshape(k[:,:,s],:,1) for _ in 1:1, s in axes(k,3), _ in 1:1]
    acq = RecoContract.acquisition(trajectory,data,(n,n); fov=(200.0,200.0,1.0))
    stage("direct")
    volume = isnothing(accelerator[]) ? direct_stack(acq) : Array(RecoContract.gpu_direct(acq,accelerator[],stage))
    (; source, k, volume)
end

include("direct_plane.jl")

function reconstruct(stage=identity)
    result = reconstruct_stack(stage, 0:0)
    (; source=result.source[:,:,1], k=result.k[:,:,1], plane=result.volume[:,:,1])
end

function pixels(plane)
    # Julia's first dimension is contiguous, matching canvas x within each row.
    bytes2hex(vec(round.(UInt8, 255 .* (abs.(plane) ./ maximum(abs, plane)))))
end

end
