using Test, LinearAlgebra, Random
if !isdefined(@__MODULE__,:MRIRecoUI)
    include("../src/worker_bootstrap.jl")
end
for (sym,file) in ((:Phantom,"phantom"),(:Coils,"coils"),(:SenseSolver,"sense_solver"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1" && !isdefined(@__MODULE__,:CUDADirect)
    isdefined(@__MODULE__,:use_cuda_environment) || include("../cuda/environment.jl")
    use_cuda_environment()
    include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end

@testset "R05 sample weights and solver settings" begin
    S = MRIRecoUI.SenseSolver
    M = S.M
    f = MRIRecoUI.Coils.training(32,24,4)
    a = f.acq
    n,c = size(only(a.kdata))
    w = ComplexF32.(range(0,1;length=n))
    W = M.WeightingOp(ComplexF32;weights=S.sample_weights(w,a),rep=c)
    @test reshape(W*M.multiCoilData(a,1,1),n,c) ≈ only(a.kdata).*w
    for bad in (repeat(w,c),w[1:end-1],zero(w),-w,w.*im,w.*NaN,reshape(w,:,1))
        @test_throws ErrorException S.sample_weights(bad,a)
    end
    if isdefined(M,:MRIRecoPlan)
        M.with(M.MRIRECO_CONTEXT=>M.MRIRecoContext(a)) do
            uniform = only(M.UniformWeightingParameters()(M.MultiCoilReconstruction))
            @test length(uniform)==n*c
            @test_throws ErrorException S.sample_weights(uniform,a)
            @test_throws DimensionMismatch M.CustomWeightingParameters(;weights=[w])(M.MultiCoilReconstruction)
        end
    end
    @test_throws ErrorException S.solve(a,f.truth,3,0.002;tol=NaN)
    @test_throws ErrorException S.solve(a,f.truth,3,0.002;tv=(cg=3,inner=4),absTol=-1)
end

@testset "R05 single-group iterative parity" begin
    S = MRIRecoUI.SenseSolver
    M = S.M
    plan = isdefined(M,:MRIRecoPlan)
    f = MRIRecoUI.Coils.training(32,24,4)
    nodes = zeros(Float32,2,16,30)
    for i in 1:16,j in 1:30
        nodes[:,i,j] .= (cospi(j/15),sinpi(j/15)).*(0.45*((i-1)/15)^2)
    end
    signal = ComplexF32[cis(i*j/100) for i in 1:480,j in 1:4]
    t = (;np=30,ns=16,count=480,dwell=2.0,radialBlock=nothing)
    radial = S.radial((;signal,nodes,t,dims=(32,24),fov=(160.,120.,5.)))
    for a in (f.acq,radial), (tv,ab) in ((nothing,0f0),((cg=4,inner=6),0f0),((cg=4,inner=6),1f-6))
        dims = (32,24)
        tol,rho,inner = 2f-5,0.15f0,3f-5
        weight = 0.002f0
        tr = M.trajectory(a)
        # The prior operator path is also used by the joint echo worker.
        sys = S.solve(a,f.truth,4,weight;system=true)
        ref = isnothing(tv) ? S.solve_cg(sys.A,sys.b,dims,tr,Array,4,weight,identity,tol) :
            S.solve_tv(sys.A,sys.b,dims,tr,Array,4,weight,tv,identity,tol,rho,inner,ab)
        limit = M.isCartesian(tr) ? 2f-5 : 2f-4
        if plan && (isnothing(tv) || ab>0)
            algo = S.iterative_plan(dims,Array,reshape(f.truth,32,24,1,4),4,weight,tv,tol,rho,inner,ab,(;))
            native = reshape(Array(M.reconstruct(algo,a)),dims)
            @test native ≈ ref.output rtol=limit
        end
        for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,))
            ticks = Int[]
            z = S.solve(a,f.truth,4,weight;tv,gpu,tol,rho,innerTol=inner,absTol=ab,progress=i->push!(ticks,i))
            delta = norm(z.output-ref.output)/norm(ref.output)
            @info "R05" cart=M.isCartesian(tr) tv ab cuda=!isnothing(gpu) delta
            @test delta < (isnothing(gpu) || M.isCartesian(tr) ? limit : 1f-3)
            @test startswith(z.stats.route,plan ? "multiCoil plan" : "MRIReco operators")
            @test occursin("adapter",z.stats.route)==(plan && !isnothing(tv) && iszero(ab))
            @test ticks==collect((isnothing(tv) ? 0 : 1):z.stats.steps)
            @test z.stats.steps==ref.stats.steps && z.stats.stop==ref.stats.stop
            @test z.stats.effective ≈ ref.stats.effective rtol=1e-3
            @test all(isfinite,z.stats.residuals)
            if !isnothing(tv)
                @test (z.stats.rho,z.stats.innerTol,z.stats.absTol)==(rho,inner,ab)
                @test length(z.stats.dual)==length(z.stats.residuals)==z.stats.steps
                @test all(isfinite,z.stats.dual)
            end
            flush(stdout)
        end
    end
end
