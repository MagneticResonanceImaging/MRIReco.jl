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

@testset "R06 ADC provenance and field limits" begin
    S = MRIRecoUI.SenseSolver
    a = MRIRecoUI.Coils.training(32,24,4).acq
    adc = [0.1j+1e-4i for j in 1:24 for i in 0:31]
    field = (;map=fill(ComplexF32(0,100),32,24),echo=15.5,dwell=100.,adc)
    _,phase = S.field_encoding(a,field,Array)
    @test phase ≈ repeat(cis.(-100 .* ((0:31).-15.5).*1e-4),24) rtol=2e-6
    original = copy(S.M.trajectory(a).times)
    for bad in ((;echo=-1),(;echo=32),(;echo=NaN),(;dwell=0),(;dwell=Inf),
                (;adc=adc[2:end]),(;adc=reverse(adc)),(;adc=adc.*2),
                (;adc=fill(NaN,length(adc))),(;map=fill(-1f0+0im,32,24)),
                (;map=fill(ComplexF32(0,6000),32,24)),(;map=zero(field.map[1:16,:])))
        @test_throws ErrorException S.field_encoding(a,merge(field,bad),Array)
        @test S.M.trajectory(a).times==original
    end
    @test S.series_order(1.)==10
    @test_throws ErrorException S.series_order(1.01)
    @test_throws ErrorException S.series_order(0.8,1e-15)
    wide = (;field...,map=ComplexF32[im*30i for i in 1:32,j in 1:24])
    @test first(S.field_encoding(a,wide,Array))==wide.map
    @test all(isfinite,S.direct(a,wide).output)
    if get(ENV,"MRIUI_TEST_CUDA","")=="1"
        @test_throws ErrorException S.field_encoding(a,wide,CUDADirect.C)
    end
end

@testset "R06 complex field predictions and paired adjoints" begin
    S = MRIRecoUI.SenseSolver
    M = S.M
    rng = MersenneTwister(91)
    dims = (32,24)
    f = MRIRecoUI.Coils.training(dims...,4)
    t = (;np=30,ns=16,count=480,dwell=10.,radialBlock=nothing)
    nodes = zeros(Float32,2,t.ns,t.np)
    for i in 1:t.ns,j in 1:t.np
        nodes[:,i,j] .= (cospi(j/15),sinpi(j/15)).*(0.45*((i-1)/15)^2)
    end
    radial = S.radial((;nodes,t,dims,signal=randn(rng,ComplexF32,t.count,4),fov=(160.,120.,5.)))
    for a in (f.acq,radial)
        cart = a===f.acq
        echo,dwell = cart ? (15.5,100.) : (0.,10.)
        x = zeros(ComplexF32,dims)
        x[12,13] = 1
        for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,))
            D = isnothing(gpu) ? Array : gpu.C
            base = S.solve(a,f.truth,3,0.002;gpu,system=true)
            known = Array(base.A*D(vec(x)))
            y = D(randn(rng,ComplexF32,length(known)))
            for z in (0f0,100f0,-100f0,nothing)
                map = isnothing(z) ? ComplexF32[2+10im*i for i in 1:32,j in 1:24] :
                                     fill(ComplexF32(0,z),dims)
                field = (;map,echo,dwell)
                A,b = S.solve(a,f.truth,3,0.002;gpu,field,system=true)
                @test Array(b) ≈ Array(base.b) rtol=1e-5
                u = D(vec(x))
                v = Array(A*copy(u))
                back = Array(A'*copy(y))
                times = M.trajectory(a).times
                expected = known .* repeat(exp.(-map[12,13].*times),4)
                err = norm(v-expected)/norm(expected)
                adj = abs(dot(v,Array(y))-dot(vec(x),back))/(norm(v)*norm(y))
                @info "R06" cart cuda=!isnothing(gpu) z err adj
                @test all(isfinite,v) && all(isfinite,back)
                @test err < (isnothing(z) ? 2e-3 : 2e-5)
                @test adj < 2e-5
                if !cart && isnothing(z)
                    @test iszero(first(back))
                end
                if cart && z!==nothing && z!=0
                    signal = only(a.kdata).*exp.(-map[1].*times)
                    shifted = M.AcquisitionData([M.trajectory(a)],reshape([signal],1,1,1);encodingSize=dims)
                    r = S.solve(shifted,f.truth,5,0;gpu,field)
                    @test r.output ≈ f.source rtol=2e-5
                    @test S.direct(shifted,field;gpu).output ≈ abs.(f.source) rtol=2e-5
                    @test startswith(r.stats.route,isdefined(M,:MRIRecoPlan) ? "multiCoil plan" : "MRIReco operators")
                end
            end
        end
    end
end
