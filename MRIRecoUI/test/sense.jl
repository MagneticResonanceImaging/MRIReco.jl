using Test, MRIRecoUI
for (name,file) in ((:Phantom,"phantom"),(:Coils,"coils"),(:SenseSolver,"sense_solver"))
    isdefined(MRIRecoUI,name) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end

function native_sense(acq,maps,steps,l2)
    M = MRIRecoUI.Phantom.MRIReco
    nx,ny,nc = size(maps)
    params = Dict{Symbol,Any}(:reco=>"multiCoil",:reconSize=>(nx,ny),:solver=>M.CGNR,
        :senseMaps=>reshape(maps,nx,ny,1,nc),:iterations=>steps,:relTol=>1f-5,
        :reg=>M.L2Regularization(Float32(l2)),:normalizeReg=>M.MeasurementBasedNormalization())
    reshape(Array(M.reconstruction(acq,params)),nx,ny)
end

@testset "MRIRecoUI M13" begin
    U = MRIRecoUI
    S = U.SenseSolver
    M = U.Phantom.MRIReco
    f = U.Coils.training(32,24,4)
    images = f.source .* f.truth
    acq = S.cartesian(images)
    z = S.solve(acq,f.truth,10,0.001)
    @test z.output ≈ native_sense(f.acq,f.truth,10,0.001) rtol=2f-5
    @test z.stats.steps==1 && z.stats.stop=="Relative tolerance"
    @test z.stats.effective>0 && z.stats.tolerance==1f-5
    @test last(z.stats.residuals)<=z.stats.tolerance
    @test length(z.stats.residuals)==1+z.stats.steps
    @test S.solve(acq,f.truth,10,0).output ≈ f.source rtol=2f-5
    @test_throws ErrorException S.solve(acq,f.truth,51,0)
    @test_throws ErrorException S.solve(acq,f.truth,1,NaN)
    @test_throws ErrorException S.solve(acq,zero(f.truth),1,0)
    @test_throws ErrorException S.solve(acq,f.truth[:,:,1:3],1,0)
    # Nonuniform center-out samples, stored in spoke order.
    nodes = zeros(Float32,2,16,30)
    for i in 1:16,j in 1:30
        nodes[:,i,j] .= (cospi(j/15),sinpi(j/15)).*(0.45*((i-1)/15)^2)
    end
    t = (;np=30,ns=16,count=480,dwell=2.0,radialBlock=nothing)
    signal = ComplexF32[cis(i*j/100) for i in 1:480,j in 1:4]
    r = S.radial((;signal,nodes,t,dims=(32,24),fov=(160.,120.,5.)))
    a = S.solve(r,f.truth,3,0.001)
    @test a.output ≈ native_sense(r,f.truth,3,0.001) rtol=2f-4
    @test a.stats.steps==3 && a.stats.stop=="Iteration limit"
    @test a.output[1,1]==0
    @test_throws ErrorException S.radial((;signal,nodes,t=(;t...,radialBlock=:order),dims=(32,24),fov=(160.,120.,5.)))
    if get(ENV,"MRIUI_TEST_GPU","")=="1"
        push!(LOAD_PATH,joinpath(pkgdir(U),"cuda"))
        include("../cuda/direct.jl")
        CUDADirect.CUDA.functional() || error("CUDA required")
        CUDADirect.CUDA.allowscalar(false)
        @test S.solve(acq,f.truth,10,0.001;gpu=CUDADirect).output ≈ z.output rtol=2f-5
        @test S.solve(r,f.truth,3,0.001;gpu=CUDADirect).output ≈ a.output rtol=1f-3
    end
    s = serve(open_browser=false,check_cuda=false)
    try
        s.controller = :owner
        d = s.demo
        d.state = :ready
        d.coils = (;count=4,imported=false)
        v = cat(U.Coils.rss(images),images,U.Coils.estimate(images),f.truth;dims=3)
        d.result = U.ViewerResult(v,maximum(abs,v),"test","")
        request(msg,owner=:owner) = U.sense_request(s,owner,msg)
        cmd = "cg:0:0:0:reference:10:0.001"
        @test first(request(cmd,:guest)).state==:idle
        for msg in ("cg:0:0:0:espirit:10:0","cg:0:0:1:reference:1:0","cg:0:0:0:reference:0:0",
                    "cg:0:0:0:reference:10:NaN","cg:0:0:0:reference:10:-1")
            @test first(request(msg)).state==:idle
        end
        @test first(request(cmd)).state==:running
        wait(s.sense.task)
        @test s.sense.state==:ready
        @test s.sense.result.image.volume[:,:,1] ≈ z.output
        @test s.sense.result.pinned && length(s.comparison.pins)==2
        @test first(s.comparison.pins).result===d.result
        @test isnothing(U.mismatch(s.comparison.pins...))
        @test last(request("cgview:0:1:phase",:guest)).mode=="phase"
        @test isnothing(last(request("cgview:0:0:magnitude")))
        @test first(request("cgclear:0:1")).state==:idle
        @test d.result.volume===v
        @test first(request("cg:0:2:0:estimated:2:0")).state==:running
        U.demo_command!(s,"dismiss:0")
        wait(s.sense.task)
        @test isnothing(s.sense.result)
        @test length(s.comparison.pins)==2
    finally
        close(s)
    end
end
