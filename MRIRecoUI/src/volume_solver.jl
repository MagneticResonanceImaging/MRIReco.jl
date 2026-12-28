"""Calibration and reconstruction in a common 3D coil basis."""
module VolumeSolver
using LinearAlgebra
using ..Calibration, ..SenseSolver, ..Phantom
const C=Phantom.RecoContract
const M=SenseSolver.M

function smooth_coils(images,passes)
    a=copy(images)
    for _ in 1:passes, axis in 1:3
        step=ntuple(i->i==axis ? 1 : 0,4)
        left=circshift(a,step)
        right=circshift(a,.-step)
        selectdim(left,axis,1).=selectdim(a,axis,1)
        selectdim(right,axis,size(a,axis)).=selectdim(a,axis,size(a,axis))
        @. a=0.25f0*(left+2a+right)
    end
    a
end

function estimate(images,passes,cutoff)
    a=smooth_coils(images,passes)
    rss=sqrt.(sum(abs2,a;dims=4))
    peak=maximum(rss)
    isfinite(peak) && peak>0 || error("No calibration signal")
    @. a=ifelse(rss>cutoff*peak,a/max(rss,floatmin(Float32)),0f0)
    a
end

function density(p,o,gpu)
    D=isnothing(gpu) ? Array : gpu.C
    acq=p.acq
    tr=M.trajectory(acq)
    grid=M.encodingSize(acq)
    if M.isCartesian(tr)
        w=fill(ComplexF32(inv(sqrt(prod(grid)))),prod(grid))
        isnothing(p.mask) || (w .*= vec(p.mask))
        return D(w)
    elseif !isnothing(p.weights) && o.density=="geometry"
        return D(ComplexF32.(sqrt.(p.weights)))
    end
    B=M.MRIBase
    nodes=Float64.(M.kspaceNodes(tr))
    plan=isnothing(gpu) ? B.plan_nfft(nodes,grid;m=2,σ=2) : B.plan_nfft(D,nodes,grid;m=2,σ=2)
    w=B.sdc(plan;iters=o.diters)
    all(isfinite,w) && minimum(w)>0 || error("Invalid density")
    ComplexF32.(sqrt.(w))
end

include("volume_echo.jl")
include("streamed.jl")

function reconstruct(p,images,o;gpu=nothing,W=nothing,field=nothing,progress=identity)
    D=isnothing(gpu) ? Array : gpu.C
    grid=M.encodingSize(p.acq)
    nc=M.numChannels(p.acq)
    size(images)==(grid...,nc) && all(isfinite,images) || error("Input geometry changed")
    2<=o.rank<=nc && o.white==!isnothing(W) || error("Invalid coil settings")
    if get(o,:stream,false)
        isnothing(field) || error("Streaming does not support field correction")
        return streamed_solve(p,images,o,D,progress)
    end
    weights3=density(p,o,gpu)
    tr=M.trajectory(p.acq)
    encoding=M.isCartesian(tr) ? (;) : (;oversamplingFactor=o.os,kernelSize=o.kernel)
    basis=isnothing(W) ? nothing : D(W)
    calibrated,T,energy=Calibration.transform(D===Array ? images : D(images),o.rank,basis)
    maps=estimate(calibrated,o.passes,o.cutoff)
    signal=only(p.acq.kdata)
    transformed=isnothing(T) ? signal : Array((D===Array ? signal : D(signal))*T)
    acq=C.acquisition(tr,reshape([transformed],1,1,1),grid;fov=p.fov)
    method=o.method=="rss" ? :field : o.method=="tv" ? :tv : :sense
    req=C.request(acq,gpu;method)
    result=C.execute(req,gpu) do a
        if method==:field
            SenseSolver.direct(a,field;gpu,weights3,encoding)
        else
            tv=method==:tv ? (;o.cg,o.inner) : nothing
            SenseSolver.solve(a,maps,o.iterations,o.weight;gpu,progress,tv,field,weights3,encoding,
                tol=o.tol,rho=o.rho,innerTol=o.innerTol,absTol=o.absTol)
        end
    end
    label=SenseSolver.encoding_label(acq,field,gpu)
    (;result.output,maps=Array(maps),stats=(;result.stats...,energy,encoding=label))
end
end
