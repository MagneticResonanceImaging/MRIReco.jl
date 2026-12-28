using Test, MRIRecoUI
for (name,file) in ((:Phantom,"phantom"),(:Coils,"coils"),(:SenseSolver,"sense_solver"))
    isdefined(MRIRecoUI,name) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end

function native_tv(acq,maps,weight)
    M = MRIRecoUI.SenseSolver.M
    nx,ny,nc = size(maps)
    params = Dict{Symbol,Any}(:reco=>"multiCoil",:reconSize=>(nx,ny),:solver=>M.ADMM,
        :senseMaps=>reshape(maps,nx,ny,1,nc),:iterations=>6,:iterationsCG=>5,
        :rho=>0.1f0,:relTol=>1f-5,:tolInner=>1f-5,:absTol=>0f0,
        :reg=>M.TVRegularization(weight;shape=(nx,ny),iterationsTV=10),
        :normalizeReg=>M.MeasurementBasedNormalization())
    reshape(Array(M.reconstruction(acq,params)),nx,ny)
end

@testset "MRIRecoUI M14" begin
    U = MRIRecoUI
    S = U.SenseSolver
    f = U.Coils.training(32,24,4)
    images = f.source .* f.truth
    acq = S.cartesian(images)
    tv = (cg=5,inner=10)
    run_tv(a,w=0.002f0;gpu=nothing) = S.solve(a,f.truth,6,w;tv,gpu)
    z = run_tv(acq)
    @test z.output ≈ native_tv(f.acq,f.truth,0.002f0) rtol=2f-5
    @test z.stats.steps==length(z.stats.residuals)==length(z.stats.dual)
    @test all(isfinite,z.stats.dual) && all(isfinite,z.stats.residuals)
    @test z.stats.effective>0 && z.stats.cg==5 && z.stats.inner==10
    variation(x) = sum(abs,diff(x,dims=1))+sum(abs,diff(x,dims=2))
    stronger = run_tv(acq,0.02f0)
    @test variation(stronger.output)<variation(z.output)
    @test run_tv(acq).output ≈ z.output
    @test_throws ErrorException run_tv(acq,0f0)
    @test_throws ErrorException S.solve(acq,f.truth,1,0.002;tv)
    @test_throws ErrorException S.solve(acq,f.truth,6,0.002;tv=(cg=0,inner=10))
    nodes = zeros(Float32,2,16,30)
    for i in 1:16,j in 1:30
        nodes[:,i,j] .= (cospi(j/15),sinpi(j/15)).*(0.45*((i-1)/15)^2)
    end
    t = (;np=30,ns=16,count=480,dwell=2.0,radialBlock=nothing)
    signal = ComplexF32[cis(i*j/100) for i in 1:480,j in 1:4]
    r = S.radial((;signal,nodes,t,dims=(32,24),fov=(160.,120.,5.)))
    a = run_tv(r)
    @test a.output ≈ native_tv(r,f.truth,0.002f0) rtol=2f-4
    @test a.output[1,1]==0
    if get(ENV,"MRIUI_TEST_GPU","")=="1"
        push!(LOAD_PATH,joinpath(pkgdir(U),"cuda"))
        isdefined(@__MODULE__,:CUDADirect) || include("../cuda/direct.jl")
        CUDADirect.CUDA.allowscalar(false)
        @test run_tv(acq;gpu=CUDADirect).output ≈ z.output rtol=2f-5
        @test run_tv(r;gpu=CUDADirect).output ≈ a.output rtol=1f-3
    end
    s = serve(open_browser=false,check_cuda=false)
    try
        s.controller = :owner
        d = s.demo
        d.state = :ready
        d.coils = (;count=4,imported=false)
        v = cat(U.Coils.rss(images),images,U.Coils.estimate(images),f.truth;dims=3)
        d.result = U.ViewerResult(v,maximum(abs,v),"test","")
        req(msg,owner=:owner) = first(U.sense_request(s,owner,msg))
        cmd = "tv:0:0:0:reference:6:0.002:5:10"
        @test req(cmd,:guest).state==:idle
        for bad in ("1:0.002:5:10","6:0:5:10","6:0.002:21:10","6:0.002:5:51","6:NaN:5:10","6:0.01:x:1")
            @test req("tv:0:0:0:reference:"*bad).state==:idle
        end
        @test req("cg:0:0:0:reference:10:0.001").state==:running
        wait(s.sense.task)
        @test req(cmd).state==:ready
        @test req("tv:0:1:0:reference:6:0.002:5:10").state==:running
        wait(s.sense.task)
        @test s.sense.state==:ready
        @test s.sense.result.image.volume[:,:,1] ≈ z.output
        pins = s.comparison.pins
        @test [p.meta.kind for p in pins]==["RSS","CG-SENSE","CS-TV"]
        @test isnothing(U.mismatch(pins[2],pins[3]))
        @test isnothing(U.mismatch(pins[1],pins[3]))
        @test pins[1].result.volume===v
    finally
        close(s)
    end
end
