# The full echo basis preserves one complex image per TE. A single native
# encoding spans all echoes, or each block handles its own sampling geometry.
function echo_operator(systems,te,beta,D)
    ne=length(te)
    2<=ne<=8 && length(systems) in (1,ne) && all(isfinite,te) && first(te)>0 &&
        all(>(0),diff(te)) && 0<=beta<=1 || error("Invalid echo series")
    stacked=length(systems)==1
    width=size(first(systems).A,2)
    n=stacked ? div(width,ne) : width
    n>0 && (!stacked || n*ne==width) &&
        all(s->size(s.A)==(length(s.b),width),systems) || error("Incompatible echo encoding")
    offsets=cumsum([0;[length(s.b) for s in systems]])
    rows=last(offsets)
    m=rows+n*(ne-1)
    # Normalize gaps by the mean TE interval. Uniform spacing gives sqrt(beta).
    w=sqrt.(Float32.(beta .* ((last(te)-first(te))/(ne-1)) ./ diff(te)))
    all(isfinite,w) || error("Invalid echo spacing")
    samples(i)=offsets[i]+1:offsets[i+1]
    cols(i)=(i-1)*n+1:i*n
    block(i)=stacked ? (1:n*ne) : cols(i)
    tail(i)=rows+(i-1)*n+1:rows+i*n
    function forward!(y,x)
        for i in eachindex(systems)
            view(y,samples(i)) .= systems[i].A * copy(view(x,block(i)))
        end
        for i in 2:ne
            @views y[tail(i-1)] .= w[i-1] .* (x[cols(i)] .- x[cols(i-1)])
        end
        y
    end
    function backward!(x,y)
        for i in eachindex(systems)
            view(x,block(i)) .= adjoint(systems[i].A) * copy(view(y,samples(i)))
        end
        for i in 2:ne
            @views x[cols(i)] .+= w[i-1] .* y[tail(i-1)]
            @views x[cols(i-1)] .-= w[i-1] .* y[tail(i-1)]
        end
        x
    end
    S=typeof(D{ComplexF32}(undef,0))
    A=M.MRIOperators.LinearOperators.LinearOperator(ComplexF32,m,n*ne,false,false,forward!,nothing,backward!;S)
    b=similar(first(systems).b,m)
    fill!(b,0)
    for i in eachindex(systems)
        view(b,samples(i)) .= systems[i].b
    end
    (;A,b)
end

# Full Cartesian sampling gives identical weights across echoes and coils.
# Do not use the preset's repeated weights for masks or unequal readouts.
function stacked_system(acqs,grid,fov,algo,D)
    context=M.AcquisitionData(M.trajectory.(acqs),reshape([only(a.kdata) for a in acqs],:,1,1);
                              encodingSize=grid,fov)
    combined=M.with(M.MRIRECO_CONTEXT=>M.MRIRecoContext(grid,context,D)) do
        p=algo.parameter.parameter
        E=p.encodingParams(typeof(algo),1,p.coilParams.senseMaps)
        weights=p.weightingParams(algo)
        length(weights)==size(E,1) || error("Inconsistent stacked weights")
        W=M.WeightingOp(ComplexF32;weights)
        (;A=W ∘ E,b=W*D(M.multiCoilMultiEchoData(context,1)))
    end
    [combined],context
end

function temporal_basis(te,model)
    n=length(te)
    spec=parentmodule(@__MODULE__).temporal_spec(model,n)
    model=="full" && return nothing
    if !isempty(spec.bins)
        return ComplexF32[(i==j)/sqrt(count(==(j),spec.bins)) for i in spec.bins,j in 1:spec.rank]
    end
    z=2 .* (Float64.(te) .- first(te)) ./ (last(te)-first(te)) .- 1
    V=hcat((z.^k for k in 0:spec.rank-1)...)
    cond(V)<1e6 || error("Echo times are too close for this basis")
    ComplexF32.(Matrix(qr(V).Q))
end

function echo_reconstruction(ps,images,o,te,beta;gpu=nothing,progress=identity,model="full",compare=false)
    D=isnothing(gpu) ? Array : gpu.C
    o.method=="cg" && !o.white && length(ps)==length(te) && 2<=length(te)<=8 &&
        all(isfinite,te) && first(te)>0 && all(>(0),diff(te)) && 0<=beta<=1 || error("Invalid series")
    1<=o.iterations<=50 && 0<=o.weight<=1 && 0<o.tol<=0.1 || error("Invalid echo controls")
    grid=M.encodingSize(first(ps).acq)
    nc=M.numChannels(first(ps).acq)
    size(images)==(grid...,nc) && all(isfinite,images) && 2<=o.rank<=nc || error("Invalid calibration")
    basis=temporal_basis(te,model)
    plane=length(grid)==2
    if plane
        # The UTE worker supplies first-echo sensitivity maps in recorded channel order.
        maps,T,energy=D(images),nothing,1.0
    else
        calibrated,T,energy=Calibration.transform(D(images),o.rank,nothing)
        maps=estimate(calibrated,o.passes,o.cutoff)
    end
    joint=!iszero(beta) || !isnothing(basis)
    cart=M.isCartesian(M.trajectory(first(ps).acq))
    encoding=cart || plane ? (;) : (;oversamplingFactor=o.os,kernelSize=o.kernel)
    useplan=isdefined(M,:MRIRecoPlan)
    corrected=any(p->!isnothing(get(p,:field,nothing)),ps)
    corrected && !plane && error("Expected a verified plane")
    stacked=!corrected && useplan && joint && !compare && cart && all(p->isnothing(p.mask),ps)
    acqs=map(ps) do p
        M.encodingSize(p.acq)==grid && M.numChannels(p.acq)==nc && p.fov==first(ps).fov ||
            error("Inconsistent echo geometry")
        tr=M.trajectory(p.acq)
        M.isCartesian(tr)==cart || error("Incompatible echo sampling")
        signal=only(p.acq.kdata)
        data=isnothing(T) ? signal : Array(D(signal)*T)
        C.acquisition(tr,reshape([data],1,1,1),grid;fov=p.fov)
    end
    sens=plane ? reshape(maps,grid...,1,nc) : maps
    algo=useplan ? SenseSolver.iterative_plan(grid,D,sens,o.iterations,o.weight,nothing,
        o.tol,0.1f0,SenseSolver.TOL,0f0,encoding;absolute=true,stacked) : nothing
    if stacked
        systems,context=stacked_system(acqs,grid,first(ps).fov,algo,D)
    else
        context=first(acqs)
        systems=map(ps,acqs) do p,acq
            weights3=plane ? nothing : density(p,o,gpu)
            C.execute(C.request(acq,gpu;method=:sense),gpu) do a
                if !isnothing(get(p,:field,nothing))
                    SenseSolver.solve(a,maps,o.iterations,o.weight;gpu,weights3,encoding,system=true,field=p.field)
                elseif useplan
                    SenseSolver.planned_system(a,algo,D,gpu,weights3,false,ComplexF32[],nothing,1e-7;system=true)
                else
                    SenseSolver.solve(a,maps,o.iterations,o.weight;gpu,weights3,encoding,system=true)
                end
            end
        end
    end
    route=stacked ? "multiCoilMultiEcho plan" : useplan ? "multiCoil plan per echo" : "MRIReco operators"
    corrected && (route="Field-corrected MRIReco operators")
    route*=!joint ? " / Independent solves" : isnothing(basis) ? " / TE-weighted differences" : " / Temporal subspace"
    function solve(s,dims,offset)
        tick=i->progress(i+offset)
        if useplan
            solver=M.with(M.MRIRECO_CONTEXT=>M.MRIRecoContext(grid,context,D)) do
                H=M.normalOperator(s.A;M.normalOpParams(D)...)
                algo.parameter.parameter.solverParams(algo,s.A,H)
            end
            return SenseSolver.observe_cg(solver,s.b,dims,nothing,D,o.iterations,o.weight,tick,o.tol,route)
        end
        SenseSolver.solve_cg(s.A,s.b,dims,nothing,D,o.iterations,o.weight,tick,o.tol;normalize=M.NoNormalization())
    end
    baseline=nothing
    if !joint || compare
        runs=[solve(s,grid,(i-1)*o.iterations) for (i,s) in enumerate(systems)]
        output=cat((r.output for r in runs)...;dims=length(grid)+1)
        compare && (baseline=output)
        stats=(;steps=sum(r.stats.steps for r in runs),effective=o.weight,
            stop=all(r->r.stats.stop=="Relative tolerance",runs) ? "Relative tolerance" : "Iteration limit",
            seconds=sum(r.stats.seconds for r in runs),finals=[last(r.stats.residuals) for r in runs])
    end
    if joint
        system=echo_operator(systems,te,beta,D)
        if isnothing(basis)
            run=solve(system,(grid...,length(te)),0)
            output=run.output
        else
            B=M.SubspaceOp(D(basis),grid,length(te))
            run=solve((;A=system.A ∘ B,b=system.b),(grid...,size(basis,2)),0)
            output=reshape(Array(B*D(vec(run.output))),grid...,length(te))
        end
        stats=run.stats
    end
    if plane && M.isCircular(M.trajectory(first(acqs)))
        for a in (output,baseline)
            isnothing(a) && continue
            for i in eachindex(te)
                im=a[:,:,i]
                M.circularShutter!(im,1.0)
                a[:,:,i]=im
            end
        end
    end
    (;output,baseline,maps=Array(maps),stats=(;stats...,route,energy,encoding=corrected ? "Per-echo field" : "Off",te,beta,model))
end
