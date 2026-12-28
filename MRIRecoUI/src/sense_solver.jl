# Single-group CG-SENSE with the same native operators as MRIReco multiCoil.
module SenseSolver
import MRIReco as M
import FFTW
using LinearAlgebra: norm
using ..Coils
using ..Phantom: RecoContract

const TOL = 1f-5
const SEGMENTATION = (;alpha=1.75,m=3.0)
include("iterative_plan.jl")

function cartesian(images,device=Array)
    nx,ny,nc = size(images)
    axes = (1,2)
    k = FFTW.fftshift(FFTW.fft(FFTW.ifftshift(device(images),axes),axes),axes)
    tr = M.CartesianTrajectory(Float32,ny,nx)
    RecoContract.acquisition(tr,reshape([reshape(Array(k),:,nc)],1,1,1),(nx,ny))
end

function radial(a)
    RecoContract.radial(a.signal,a.nodes,a.t,a.dims,a.fov)
end

# The trajectory is private to this worker. Sample zero is relative to the echo.
function field_encoding(acq,field,D)
    empty = ComplexF32[]
    isnothing(field) && return empty,nothing
    tr = M.trajectory(acq)
    size(field.map)==M.encodingSize(acq) || error("Map grid mismatch")
    ns = tr.numSamplingPerProfile
    ns>=2 && 0<=field.echo<=ns-1 && 0<field.dwell<=1000 || error("Invalid echo or dwell")
    all(z->isfinite(z) && 0<=real(z)<=2000 && abs(imag(z))<=Float32(10000pi),field.map) ||
        error("Invalid complex field")
    times = Float32.(((0:ns-1) .- field.echo) .* (field.dwell * 1e-6))
    adc = get(field,:adc,nothing)
    if isnothing(adc)
        relative = repeat(times,tr.numProfiles*tr.numSlices)
    else
        # ADC timestamps are absolute seconds. Reference each spoke to its
        # own (possibly fractional) echo position before reducing precision.
        length(adc)==ns*tr.numProfiles*tr.numSlices && all(isfinite,adc) || error("Incomplete ADC timing")
        t = reshape(adc,ns,:)
        for j in axes(t,2), k in 2:ns
            dt = (t[k,j]-t[k-1,j])*1e6
            dt>0 && isapprox(dt,field.dwell;rtol=1e-5,atol=1e-5) || error("Inconsistent ADC timing")
        end
        i = floor(Int,field.echo)+1
        origin = t[i:i,:] .+ (field.echo+1-i) .* (t[min(i+1,ns):min(i+1,ns),:] .- t[i:i,:])
        relative = vec(Float32.(t .- origin))
    end
    length(relative)==size(only(acq.kdata),1) || error("Timing does not match the signal")
    duration = maximum(abs,relative)
    bound = duration*maximum(abs,field.map)
    duration>0 && bound<=8 || error("Invalid field duration or strength")
    spatial = !all(==(first(field.map)),field.map)
    spatial && bound>1 && (D!==Array || ndims(field.map)==3) && error("Spatial field exceeds series limit")
    tr.times = relative
    tr.TE = 0f0
    tr.AQ = Float32(ns*field.dwell*1e-6)
    z = first(field.map)
    # A spatially constant map has zero expansion bandwidth. Use its exact
    # diagonal modulation and avoid a singular time-segmentation basis.
    spatial && return field.map,nothing
    iszero(z) && return empty,nothing
    empty,exp.(-z .* D(tr.times))
end

# MRIOperators 0.4.3's segmented CUDA adjoint produced nonfinite pixels.
# Apply the separable expansion of exp(-z*t) around t=0 on the original
# device operator. Normalize both factors before taking powers. At |zt| <= 1
# the omitted tail is bounded by e / 11!. Larger fields use the host operator.
function series_order(bound,tolerance=1e-7)
    0<=bound<=1 && tolerance in (1e-7,1e-6,1e-5) || error("Unsupported field expansion")
    first(k for k in 1:10 if exp(bound)*bound^(k+1)/factorial(k+1)<tolerance)
end

function encoding_label(acq,field,gpu)
    isnothing(field) && return "Off"
    z = first(field.map)
    all(==(z),field.map) && return iszero(z) ? "Zero field" : "Exact sample modulation"
    if isnothing(gpu) && ndims(field.map)==2
        return "MRIReco NFFT · α 1.75 · m 3"
    end
    accuracy = get(field,:accuracy,1e-7)
    order = series_order(maximum(abs,M.trajectory(acq).times)*maximum(abs,field.map),accuracy)
    "Paired series · order $order · tail < $accuracy"
end

function device_field(op,tr,cmap,D,S;tolerance=1e-7)
    (isempty(cmap) || (D===Array && ndims(cmap)==2)) && return op
    scale = maximum(abs,tr.times)
    bound = scale*maximum(abs,cmap)
    scale>0 && bound<=1 || error("Unsupported series duration")
    n,m = size(op)
    t = D(tr.times ./ scale)
    z = D(vec(cmap) .* (-scale))
    mask = if M.isCircular(tr)
        aperture = ones(ComplexF32,size(cmap))
        M.circularShutter!(aperture,1.0)
        D(vec(aperture))
    end
    terms = series_order(bound,tolerance)
    function forward!(out,x)
        a = isnothing(mask) ? copy(x) : x .* mask
        copyto!(out,op*a)
        for k in 1:terms
            a .*= z ./ k
            reshape(out,length(t),:) .+= (t .^ k) .* reshape(op*a,length(t),:)
        end
        out
    end
    function backward!(out,y)
        copyto!(out,adjoint(op)*y)
        b = copy(y)
        p = one.(z)
        for k in 1:terms
            reshape(b,length(t),:) .*= t
            p .*= conj.(z) ./ k
            out .+= p .* (adjoint(op)*b)
        end
        isnothing(mask) || (out .*= mask)
        out
    end
    M.MRIOperators.LinearOperators.LinearOperator(ComplexF32,n,m,false,false,forward!,nothing,backward!;S)
end

function direct(acq,field;gpu=nothing,weights3=nothing,encoding=(;))
    D = isnothing(gpu) ? Array : gpu.C
    dims = M.encodingSize(acq)
    tr = M.trajectory(acq)
    cmap,modulation = field_encoding(acq,field,D)
    S = typeof(D{ComplexF32}(undef,0))
    opts = length(dims)==3 ? encoding : isnothing(gpu) && !isempty(cmap) ? SEGMENTATION : (;)
    native = isnothing(gpu) && length(dims)==2 && !isempty(cmap)
    use_plan = native && isdefined(M,:MRIRecoPlan)
    correction = use_plan ? RecoContract.direct_algorithm(dims;cmap).parameter.cmap :
                 native ? cmap : ComplexF32[]
    base = only(M.encodingOps_simple(acq,dims;correctionMap=correction,S,opts...))
    op = device_field(base,tr,cmap,D,S;tolerance=isnothing(field) ? 1e-7 : get(field,:accuracy,1e-7))
    density = !isnothing(weights3) ? abs2.(weights3) : !isnothing(gpu) && !M.isCartesian(tr) ? gpu.density(tr,dims) :
              D(abs2.(only(M.samplingDensity(acq,dims))))
    rss = D(zeros(Float32,dims))
    seconds = @elapsed for c in 1:M.numChannels(acq)
        signal = D(M.kData(acq,1,c,1,rep=1)) .* density
        isnothing(modulation) || (signal .*= conj.(modulation))
        image = adjoint(op)*signal
        image isa D && all(isfinite,image) || error("Invalid adjoint result")
        rss .+= reshape(abs2.(image),dims)
    end
    output = ComplexF32.(Array(sqrt.(rss)))
    all(isfinite,output) || error("Invalid RSS")
    M.isCircular(tr) && M.circularShutter!(output,1.0)
    route = use_plan ? "Direct plan + tuned NFFT" : "MRIReco adjoint"
    (;output,stats=(;route,seconds,steps=0,stop="Direct adjoint",effective=nothing))
end

# The acquisition is weighted without phase. The modulation belongs to the
# forward model, so its adjoint applies the conjugate exactly once.
function weighted_encoding(E,W,weights,modulation,nc)
    isnothing(modulation) ? W ∘ E : M.WeightingOp(ComplexF32;weights=weights .* modulation,rep=nc) ∘ E
end

function solve(acq,maps,iterations,l2;gpu=nothing,progress=identity,tv=nothing,
               weights3=nothing,encoding=(;),field=nothing,tol=TOL,rho=0.1f0,innerTol=TOL,absTol=0f0,system=false,options=nothing)
    dims = M.encodingSize(acq)
    nc = M.numChannels(acq)
    1<=iterations<=50 && 0<=l2<=1 && isfinite(l2) || error("Invalid settings")
    isfinite(tol) && tol>0 || error("Invalid relative tolerance")
    if !isnothing(tv)
        all(isfinite,(rho,innerTol,absTol)) && rho>0 && innerTol>0 && absTol>=0 || error("Invalid ADMM controls")
        2<=iterations<=20 && 0<l2 && 1<=tv.cg<=20 && 1<=tv.inner<=50 || error("Invalid ADMM settings")
    end
    length(dims) in (2,3) && nc>=2 && size(maps)==(dims...,nc) || error("Incompatible channels")
    D = isnothing(gpu) ? Array : gpu.C
    m = D(maps)
    all(isfinite,m) || error("Nonfinite sensitivity maps")
    power = sum(abs2,m;dims=length(dims)+1)
    maximum(power)>0 && all(x->iszero(x) || abs(x-1)<0.002f0,power) || error("Invalid map normalization")
    tr = M.trajectory(acq)
    cmap,modulation = field_encoding(acq,field,D)
    accuracy = isnothing(field) ? 1e-7 : get(field,:accuracy,1e-7)
    pnp=wavelet=absolute=false
    if !isnothing(options)
        length(dims)==2 && isnothing(weights3) || error("Use single-plane solver settings")
        parentmodule(@__MODULE__).plan_options(options.weighting,options.normalization,options.penalty,!isnothing(tv),dims)==options ||
            error("Unexpected plan settings")
        wavelet=options.penalty=="wavelet"
        pnp=options.penalty=="pnp"
        absolute=options.normalization=="absolute"
        if options.weighting=="uniform"
            # One weight per ADC sample. WeightingOp repeats it across coils.
            weights3=D(fill(ComplexF32(inv(sqrt(prod(dims)))),size(only(acq.kdata),1)))
        end
    end
    if isdefined(M,:MRIRecoPlan) && !system
        correctionMap = isnothing(gpu) && length(dims)==2 && !isempty(cmap) ? cmap : nothing
        sens = length(dims)==3 ? m : reshape(m,dims...,1,nc)
        algo = iterative_plan(dims,D,sens,iterations,l2,tv,tol,rho,innerTol,absTol,encoding;correctionMap,absolute,wavelet,pnp)
        zero_absolute = !isnothing(tv) && iszero(absTol)
        solver,b = planned_system(acq,algo,D,gpu,weights3,zero_absolute,cmap,modulation,accuracy)
        route = zero_absolute ? "multiCoil plan + zero-tolerance adapter" : "multiCoil plan"
        return isnothing(tv) ? observe_cg(solver,b,dims,tr,D,iterations,l2,progress,tol,route) :
            observe_tv(solver,b,dims,tr,D,iterations,l2,tv,progress,tol,rho,innerTol,absTol,route)
    end
    S = typeof(D{ComplexF32}(undef,0))
    opts = length(dims)==3 ? encoding : isnothing(gpu) && !isempty(cmap) ? SEGMENTATION : (;)
    base = only(M.encodingOps_parallel(acq,dims,length(dims)==3 ? m : reshape(m,dims...,1,nc);S,copyOpsFn=M.copyOpsFn(D),
        correctionMap=isnothing(gpu) && length(dims)==2 ? cmap : ComplexF32[],opts...))
    E = device_field(base,tr,cmap,D,S;tolerance=isnothing(field) ? 1e-7 : get(field,:accuracy,1e-7))
    weights = if !isnothing(weights3)
        weights3
    elseif !isnothing(gpu) && !M.isCartesian(tr)
        sqrt.(gpu.density(tr,dims))
    else
        D(only(M.samplingDensity(acq,dims)))
    end
    W = M.WeightingOp(ComplexF32;weights=sample_weights(weights,acq),rep=nc)
    WE = weighted_encoding(E,W,weights,modulation,nc)
    b = W * D(M.multiCoilData(acq,1,1))
    system && return (;A=WE,b)
    normalize=absolute ? M.NoNormalization() : M.MeasurementBasedNormalization()
    if !isnothing(tv)
        return solve_tv(WE,b,dims,tr,D,iterations,l2,tv,progress,tol,rho,innerTol,absTol;normalize,wavelet,pnp)
    end
    solve_cg(WE,b,dims,tr,D,iterations,l2,progress,tol;normalize)
end

function solve_cg(WE,b,dims,tr,D,iterations,l2,progress,tol;normalize=M.MeasurementBasedNormalization())
    solver = M.createLinearSolver(M.CGNR,WE;AHA=M.normalOperator(WE;M.normalOpParams(D)...),
        reg=M.L2Regularization(Float32(l2)),normalizeReg=normalize,
        iterations,relTol=tol)
    observe_cg(solver,b,dims,tr,D,iterations,l2,progress,tol,"MRIReco operators")
end

function observe_cg(solver,b,dims,tr,D,iterations,l2,progress,tol,route)
    residuals = Float64[]
    function observe(s,i)
        r = norm(s.state.x₀)
        isfinite(r) && s.state.z0>0 || error("Invalid normal residual")
        push!(residuals,r/s.state.z0)
        progress(i)
    end
    seconds = @elapsed image = M.solve!(solver,b;callbacks=observe)
    image isa D && all(isfinite,image) && maximum(abs,image)>0 || error("Invalid output")
    output = reshape(Array(image),dims)
    !isnothing(tr) && M.isCircular(tr) && M.circularShutter!(output,1.0)
    steps = solver.state.iteration
    effective = M.RegularizedLeastSquares.λ(solver.L2)
    stop = last(residuals)<=tol ? "Relative tolerance" : "Iteration limit"
    (;output,stats=(;route,solver=string(nameof(typeof(solver))),regularizer=string(nameof(typeof(solver.L2))),storage=string(nameof(typeof(image))),iterations,l2,effective,steps,stop,residuals,seconds,tolerance=tol))
end

function solve_tv(WE,b,dims,tr,D,iterations,weight,tv,progress,tol,rho,innerTol,absTol;normalize=M.MeasurementBasedNormalization(),wavelet=false,pnp=false)
    R = M.RegularizedLeastSquares
    reg = pnp ? neighbor_prior(weight,dims,rho) : wavelet ? M.L1Regularization(Float32(weight)) : M.TVRegularization(Float32(weight);shape=dims,iterationsTV=tv.inner)
    trafo = wavelet ? (;regTrafo=[M.MRIOperators.SparseOp(ComplexF32,"Wavelet",dims;S=typeof(D{ComplexF32}(undef,0)))]) : (;)
    solver = M.createLinearSolver(M.ADMM,WE;AHA=M.normalOperator(WE;M.normalOpParams(D)...),
        reg,normalizeReg=normalize,rho,iterations,trafo...,
        iterationsCG=tv.cg,relTol=tol,absTol,tolInner=innerTol)
    observe_tv(solver,b,dims,tr,D,iterations,weight,tv,progress,tol,rho,innerTol,absTol,"MRIReco operators")
end

function observe_tv(solver,b,dims,tr,D,iterations,weight,tv,progress,tol,rho,innerTol,absTol,route)
    R = M.RegularizedLeastSquares
    residuals = Float64[]
    dual = Float64[]
    function observe(s,i)
        i==0 && return
        r = R.solverconvergence(s.state)
        push!(residuals,only(r.primal))
        push!(dual,only(r.dual))
        isfinite(last(residuals)) && isfinite(last(dual)) || error("Invalid ADMM residual")
        progress(i)
    end
    seconds = @elapsed image = M.solve!(solver,b;callbacks=observe)
    image isa D && all(isfinite,image) && maximum(abs,image)>0 || error("Invalid output")
    output = reshape(Array(image),dims)
    M.isCircular(tr) && M.circularShutter!(output,1.0)
    steps = solver.state.iteration
    effective = R.λ(only(solver.reg))
    stop = R.converged(solver,solver.state) ? "Residual tolerances" : "Iteration limit"
    (;output,stats=(;route,solver=string(nameof(typeof(solver))),regularizer=string(nameof(typeof(only(solver.reg)))),storage=string(nameof(typeof(image))),iterations,weight,tv.cg,tv.inner,effective,steps,stop,residuals,dual,seconds,tolerance=tol,rho,innerTol,absTol))
end
end
