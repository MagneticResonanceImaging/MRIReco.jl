# A single Cartesian normal equation, accumulated one physical receiver at a time.
# The full map stack stays in host memory. Only one map and the FFT workspace
# are resident on the accelerator along with the common image and solver state.
function streamed_maps(images,o,D)
    grid=size(images)[1:3]
    maps=similar(images)
    power=D(zeros(Float32,grid))
    for c in axes(images,4)
        a=smooth_coils(D(copy(@view images[:,:,:,c:c])),o.passes)
        copyto!(maps,1+(c-1)*length(a),a,1,length(a))
        power .+= abs2.(reshape(a,grid))
    end
    power .= sqrt.(power)
    peak=maximum(power)
    isfinite(peak) && peak>0 || error("No calibration signal")
    for c in axes(maps,4)
        col=selectdim(maps,4,c)
        a=D(copy(col))
        @. a=ifelse(power>o.cutoff*peak,a/max(power,floatmin(Float32)),0f0)
        copyto!(maps,1+(c-1)*length(a),a,1,length(a))
    end
    maps
end

function streamed_system(p,maps,D)
    grid=size(maps)[1:3]
    n=prod(grid)
    signal=only(p.acq.kdata)
    size(signal)==(n,size(maps,4)) || error("Expected a dense Cartesian grid")
    rhs=D(zeros(ComplexF32,n))
    coil=similar(rhs)
    tmp=similar(rhs)
    freq=similar(rhs)
    S=typeof(rhs)
    ops=M.MRIOperators
    F=ops.FFTOp(ComplexF32;shape=grid,unitary=false,S,ops.fftParams(S)...)
    mask=isnothing(p.mask) ? nothing : D(Float32.(vec(p.mask)))
    invn=inv(Float32(n))
    scale=0.0
    function apply!(out,x)
        fill!(out,0)
        for c in axes(maps,4)
            copyto!(coil,1,maps,1+(c-1)*n,n)
            @. tmp=coil*x
            mul!(freq,F,tmp)
            isnothing(mask) || (freq .*= mask)
            mul!(tmp,adjoint(F),freq)
            @. out+=conj(coil)*tmp*invn
        end
        out
    end
    for c in axes(maps,4)
        copyto!(coil,1,maps,1+(c-1)*n,n)
        copyto!(freq,1,signal,1+(c-1)*n,n)
        isnothing(mask) || (freq .*= mask)
        scale+=sum(abs,freq)
        mul!(tmp,adjoint(F),freq)
        @. rhs+=conj(coil)*tmp*invn
    end
    H=ops.LinearOperators.LinearOperator(ComplexF32,n,n,false,true,apply!,nothing,apply!;S)
    # Preserve the original measurement normalization, before applying the adjoint.
    H,rhs,Float32(scale/(length(signal)*sqrt(n)))
end

function streamed_solve(p,images,o,D,progress)
    tr=M.trajectory(p.acq)
    grid=M.encodingSize(p.acq)
    M.isCartesian(tr) && o.rank==size(images,4) && !o.white && o.method in ("cg","tv") ||
        error("Streaming requires uncompressed Cartesian receivers")
    maps=streamed_maps(images,o,D)
    H,rhs,scale=streamed_system(p,maps,D)
    weight=o.weight*scale
    route="MRIReco Cartesian FFT / streamed coils"
    result=if o.method=="cg"
        solver=M.CGNR(;AHA=H,reg=M.L2Regularization(weight),iterations=o.iterations,relTol=o.tol)
        SenseSolver.observe_cg(solver,rhs,grid,tr,D,o.iterations,o.weight,progress,o.tol,route)
    else
        reg=M.TVRegularization(weight;shape=grid,iterationsTV=o.inner)
        solver=M.ADMM(;AHA=H,reg,rho=o.rho,iterations=o.iterations,iterationsCG=o.cg,
            relTol=o.tol,absTol=o.absTol,tolInner=o.innerTol)
        SenseSolver.observe_tv(solver,rhs,grid,tr,D,o.iterations,o.weight,(;o.cg,o.inner),progress,
            o.tol,o.rho,o.innerTol,o.absTol,route)
    end
    (;result.output,maps,stats=(;result.stats...,energy=1.0,encoding="Off",coilBlock=1))
end
