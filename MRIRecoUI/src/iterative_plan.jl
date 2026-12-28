# One private plan per solve or echo series. The full reconstruction entry point
# consumes solve! internally, so use its parameter factories to attach observers.
# Fixed denoiser registry. Dispatch only validated symbols from plan_options.
# Each real component uses a symmetric four-neighbor stencil with reflecting edges.
function neighbor_filter(x)
    y=copy(x)
    @views for dim in 1:2
        lo=selectdim(x,dim,1:size(x,dim)-1)
        hi=selectdim(x,dim,2:size(x,dim))
        delta=(hi .- lo) .* 0.125f0
        selectdim(y,dim,1:size(x,dim)-1) .+= delta
        selectdim(y,dim,2:size(x,dim)) .-= delta
    end
    y
end
const DENOISERS=(neighbor_v1=neighbor_filter,)
function neighbor_prior(weight,dims,rho)
    0<weight<=2rho || error("PnP needs a weight no greater than twice rho")
    R=M.RegularizedLeastSquares
    R.PnPRegularization(Float32(weight);model=DENOISERS.neighbor_v1,shape=collect(dims),
        input_transform=R.IdentityTransform)
end

function iterative_plan(dims,D,maps,iterations,weight,tv,tol,rho,innerTol,absTol,encoding;
                        correctionMap=nothing,absolute=false,stacked=false,wavelet=false,pnp=false)
    stacked && (!absolute || !isnothing(tv) || !isnothing(correctionMap)) && error("Invalid echo preset")
    preset = stacked ? "multiCoilMultiEcho" : "multiCoil"
    normalization = absolute ? M.NoNormalization() : M.MeasurementBasedNormalization()
    path = joinpath(pkgdir(M),"reco_plans",preset*".toml")
    isfile(path) || error("Missing bundled multiCoil preset")
    all(k->k in (:oversamplingFactor,:kernelSize),keys(encoding)) || error("Unsupported encoding option")
    is_tv = !isnothing(tv)
    solver = is_tv ? M.ADMM : M.CGNR
    wavelet && !is_tv && error("Wavelet L1 requires ADMM")
    pnp && (!is_tv || wavelet || !absolute || stacked) && error("Invalid PnP plan")
    reg = pnp ? neighbor_prior(weight,dims,rho) : wavelet ? M.L1Regularization(Float32(weight)) : is_tv ? M.TVRegularization(Float32(weight);shape=dims,iterationsTV=tv.inner) :
                  M.L2Regularization(Float32(weight))
    # The plan validates absTol > 0. Preserve a requested zero explicitly
    # through the public solver constructor instead of accepting its default.
    extra = is_tv ? (;iterationsCG=tv.cg,rho,tolInner=innerTol,
                      absTol=iszero(absTol) ? nothing : absTol) : (;)
    transform=wavelet ? (;sparseTrafo="Wavelet") : (;)
    plan = M.MRIRecoPlan(path;reconSize=dims,arrayType=D,senseMaps=maps,
        solver,reg,normalizeReg=normalization,iterations,
        relTol=tol,correctionMap,extra...,encoding...,transform...)
    algo = M.build(plan)
    expected = stacked ? M.MultiCoilMultiEchoReconstruction : M.MultiCoilReconstruction
    algo isa expected || error("Unexpected iterative preset")
    ctx = algo.parameter
    p = ctx.parameter
    s = p.solverParams
    ctx.reconSize==dims && ctx.arrayType===D && p isa M.MultiCoilIterativeParameters &&
        p.weightingParams isa M.DensityWeightingParameters &&
        p.coilParams.senseMaps===maps && isempty(p.coilParams.noiseData) &&
        p.encodingParams.correctionMap===correctionMap &&
        all(k->getproperty(p.encodingParams,k)==encoding[k],keys(encoding)) &&
        (!wavelet || s.regParams.sparsityParams.sparseTrafo=="Wavelet") &&
        s.solver===solver && s.regParams.reg===reg && s.iterations==iterations &&
        s.normalizeReg isa typeof(normalization) && s.relTol==tol &&
        all(k->getproperty(s,k)==extra[k],keys(extra)) ||
        error("The multiCoil preset changed a requested parameter")
    algo
end

function sample_weights(w,acq)
    n,c = size(only(acq.kdata))
    ndims(w)==1 && length(w)==n && c==M.numChannels(acq) ||
        error("Provide one weight per acquired sample, before channel repetition")
    all(x->isreal(x) && isfinite(x) && real(x)>=0,w) && maximum(real,w)>0 ||
        error("Invalid sample weights")
    w
end

function planned_system(acq,algo,D,gpu,weights3,zero_absolute,cmap,modulation,accuracy;system=false)
    p = algo.parameter.parameter
    tr = M.trajectory(acq)
    dims = M.encodingSize(acq)
    M.with(M.MRIRECO_CONTEXT => M.MRIRecoContext(dims,acq,D)) do
        # Maps already share the signal basis. No second decorrelation or device copy.
        storage = typeof(D{ComplexF32}(undef,0))
        native = p.encodingParams.correctionMap
        # The preset cannot express the validated segmentation kernel settings.
        base = if isnothing(native)
            only(p.encodingParams(typeof(algo),1,p.coilParams.senseMaps))
        else
            only(M.encodingOps_parallel(acq,dims,p.coilParams.senseMaps;S=storage,
                 copyOpsFn=M.copyOpsFn(D),correctionMap=native,SEGMENTATION...))
        end
        E = device_field(base,tr,cmap,D,storage;tolerance=accuracy)
        weights = if !isnothing(weights3)
            weights3
        elseif !isnothing(gpu) && !M.isCartesian(tr)
            sqrt.(gpu.density(tr,dims))
        else
            only(p.weightingParams(typeof(algo)))
        end
        W = M.WeightingOp(ComplexF32;weights=sample_weights(weights,acq),rep=M.numChannels(acq))
        A = weighted_encoding(E,W,weights,modulation,M.numChannels(acq))
        b = W * D(M.multiCoilData(acq,1,1))
        system && return (;A,b)
        H = M.normalOperator(A;M.normalOpParams(D)...)
        s = p.solverParams
        solver = if zero_absolute
            reg,regTrafo=s.regParams(algo,s.solver)
            M.createLinearSolver(s.solver,A;AHA=H,reg,regTrafo,normalizeReg=s.normalizeReg,
                iterations=s.iterations,rho=s.rho,iterationsCG=s.iterationsCG,relTol=s.relTol,
                absTol=0f0,tolInner=s.tolInner)
        else
            s(algo,A,H)
        end
        (;solver,b)
    end
end
