using Test, LinearAlgebra, Random
if !isdefined(@__MODULE__, :MRIRecoUI)
    include("../src/worker_bootstrap.jl")
end
for (sym,file) in ((:Phantom,"phantom"),(:MRDReader,"mrd_reader"),(:Coils,"coils"),
                   (:Calibration,"espirit"),(:SenseSolver,"sense_solver"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end
isdefined(@__MODULE__,:multichannel_fixture) || include("multichannel_fixture.jl")
if get(ENV,"MRIUI_TEST_CUDA","")=="1" && !isdefined(@__MODULE__,:CUDADirect)
    isdefined(@__MODULE__,:use_cuda_environment) || include("../cuda/environment.jl")
    use_cuda_environment()
    include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end

@testset "R04 pooled MRD noise and receiver identity" begin
    R,C = MRIRecoUI.MRDReader,MRIRecoUI.Calibration
    rng = MersenneTwister(104)
    mktempdir() do dir
        f = multichannel_fixture(joinpath(dir,"in.mrd");grid=(32,32,1),channels=2)
        for row in f.raw.profiles
            row.head.sample_time_us = 2
        end
        mask = first(f.raw.profiles).head.channel_mask
        samples = Matrix{ComplexF64}(undef,0,2)
        for n in (32,1,67)
            a = randn(rng,ComplexF32,n+2,2)
            a[:,2] .+= im .* a[:,1] .+ n/25
            samples = vcat(samples,a[2:end-1,:])
            a[[1,end],:] .= 1000
            h = R.M.AcquisitionHeader(version=1,number_of_samples=n+2,active_channels=2,
                available_channels=2,channel_mask=mask,sample_time_us=2,discard_pre=1,
                discard_post=1,flags=R.M.ACQ_IS_NOISE_MEASUREMENT)
            push!(f.raw.profiles,R.M.Profile(h,zeros(Float32,0,0),a))
        end
        function readbasis(name,nc=2)
            path = joinpath(dir,name*".mrd")
            R.MRIFiles.save(R.MRIFiles.ISMRMRDFile(path),f.raw)
            C.noise_basis(read(path),(0,0,0),nc)
        end
        W = readbasis("matched")
        samples .-= sum(samples;dims=1)./size(samples,1)
        @test W'*C.MRIReco.covariance(samples)*W ≈ I atol=1e-5
        @test_throws C.Rejected readbasis("count",3)
        h = last(f.raw.profiles).head
        h.channel_mask = Base.setindex(mask,UInt64(5),1)
        @test_throws C.Rejected readbasis("mask")
        h.channel_mask = mask
        h.measurement_uid = 2
        @test_throws C.Rejected readbasis("uid")
    end
end

@testset "R04 complex prediction and phase across whitening bases" begin
    C,S = MRIRecoUI.Calibration,MRIRecoUI.SenseSolver
    M = C.MRIReco
    N = randn(MersenneTwister(42),ComplexF64,256,4)
    N[:,3] .+= (1+im).*N[:,1]
    N .-= sum(N;dims=1)./size(N,1)
    cov = Matrix(Hermitian(M.covariance(N)))
    W = C.whitening(cov,4)
    L = inv(cholesky(Hermitian(cov)).L)
    Q = W \ Matrix(L')
    @test Q'*Q ≈ I atol=1e-5
    @test L*cov*L' ≈ I atol=1e-10
    @test_throws C.Rejected C.whitening(ones(4,4),4)
    f = MRIRecoUI.Coils.training(32,24,4)
    maps = reshape(f.truth,32,24,1,4)
    native = M.decorrelateSenseMaps(L,ComplexF64.(maps),4)
    raw = f.truth .* f.source
    @test_throws C.Rejected C.transform(raw,4,W[1:3,1:3])
    @test_throws C.Rejected C.transform(raw,4,fill(ComplexF32(NaN),4,4))
    acq = S.cartesian(raw)
    @test_throws ErrorException S.solve(acq,fill(ComplexF32(Inf),size(raw)),2,0)
    @test_throws ErrorException S.solve(acq,2f0 .* f.truth,2,0)
    for gpu in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (nothing,CUDADirect) : (nothing,))
        D = isnothing(gpu) ? Array : gpu.C
        data,T,energy = C.transform(D(raw),4,D(W))
        @test energy ≈ 1
        @test Array(T) == W
        rotated = reshape(Array(data),:,4)*Q
        @test rotated ≈ reshape(native,:,4).*vec(f.source) rtol=2e-6
        @test reshape(Array(data),:,4) ≈ reshape(raw,:,4)*W rtol=2e-6
        compressed,B,_ = C.transform(D(raw),2,D(W))
        @test reshape(Array(compressed),:,2) ≈ reshape(raw,:,4)*Array(B) rtol=2e-6
        for (signal,sens) in ((Array(data),reshape(reshape(f.truth,:,4)*W,size(raw))),
                              (reshape(ComplexF32.(rotated),size(raw)),reshape(ComplexF32.(native),size(raw))))
            scale = sqrt.(sum(abs2,sens;dims=3))
            z = S.solve(S.cartesian(signal),sens./scale,5,0;gpu)
            recovered = Array(z.output)./dropdims(scale;dims=3)
            @test recovered ≈ f.source rtol=2e-5
            @test maximum(abs,angle.(recovered[abs.(f.source).>0.1] ./ f.source[abs.(f.source).>0.1])) < 2e-5
        end
    end
end
