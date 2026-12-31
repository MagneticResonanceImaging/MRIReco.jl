# test gridding reco
function testGriddingReco(N=32;arrayType = Array)
  # image
  x = shepp_logan(N)

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian"
  params[:numProfiles] = floor(Int64, N)
  params[:numSamplingPerProfile] = N

  acqData = simulation(x, params)

  #reco

  x_approx = reconstruct("direct", acqData; reconSize = (N,N), arrayType)
  @test (norm(vec(x)-vec(x_approx))/norm(vec(x))) < 1e-2
end

# test gridding reco
function testConvertKspace(N=32;arrayType = Array)
    # image
    x = shepp_logan(N)

    # simulation
    params = Dict{Symbol, Any}()
    params[:simulation] = "fast"
    params[:trajName] = "Cartesian"
    params[:numProfiles] = floor(Int64, N)
    params[:numSamplingPerProfile] = N

    acqData = simulation(x, params)

    #reco

    x_approx = reconstruct("direct", acqData; reconSize = (N,N), arrayType)
    kspace = kDataCart(acqData)
    x_approx2 = ifftshift(ifft(ifftshift(kspace)))
    diff = abs.(x_approx2[:,:,1,1,1,1]) .- abs.(x)
    any(diff .< 1e-10)
    @test (norm(vec(x)-vec(abs.(x_approx2[:,:,1,1,1,1])))/norm(vec(x))) < 1e-10

    ## undersample kspace
    T = eltype(kspace)
    mask_idx = sample_vdpoisson((N,N),2.0,seed=1234)
    mask = zeros(T,N,N,1,1,1,1)
    mask[mask_idx] .= 1

    kspace_cs = copy(kspace)
    kspace_cs = kspace_cs .* mask

    acqCS = AcquisitionData(kspace_cs)

    x_cs = reconstruct("direct", acqCS; reconSize = (N,N), arrayType)
    x_cs2 = ifftshift(ifft(ifftshift(kspace_cs)))

    @test (norm(vec(abs.(x_cs))-vec(abs.(x_cs2[:,:,1,1,1,1])))/norm(vec(abs.(x_cs2)))) < 1e-10
end

function testConvertKspace3D(N=32;arrayType = Array)
    # image
    x = shepp_logan(N)
    x = repeat(x,1,1,N)

    # simulation
    params = Dict{Symbol, Any}()
    params[:simulation] = "fast"
    params[:trajName] = "Cartesian3D"
    params[:numProfiles] = floor(Int64, N)
    params[:numSamplingPerProfile] = N
    params[:numSlices] = N

    acqData = simulation(x, params)

    #reco

    x_approx = reconstruct("direct", acqData; reconSize = (N,N,N), arrayType)
    kspace = kDataCart(acqData)
    x_approx2 = ifftshift(ifft(ifftshift(kspace)))
    diff = abs.(x_approx2[:,:,:,1,1,1]) .- abs.(x)
    any(diff .< 1e-10)
    @test (norm(vec(x)-vec(abs.(x_approx2[:,:,:,1,1,1])))/norm(vec(x))) < 1e-10

    ## undersample kspace
    T = eltype(kspace)
    mask_idx = sample_vdpoisson((N,N),2.0,seed=1234)
    mask = zeros(T,N,N)
    mask[mask_idx] .= 1
    mask = repeat(mask,1,1,N,1,1,1)

    kspace_cs = copy(kspace)
    kspace_cs = kspace_cs .* mask

    acqCS = AcquisitionData(kspace_cs)

    x_cs = reconstruct("direct", acqCS; reconSize = (N,N,N), arrayType)
    x_cs2 = ifftshift(ifft(ifftshift(kspace_cs)))

    @test (norm(vec(abs.(x_cs))-vec(abs.(x_cs2[:,:,:,1,1,1])))/norm(vec(abs.(x_cs2)))) < 1e-10
end

function testGriddingReco3d(N=32;arrayType = Array)
  sh = ComplexF64.(shepp_logan(N))
  x = cat(sh,0.9*sh,0.8*sh,0.7*sh,0.6*sh,0.5*sh,0.4*sh,0.3*sh,dims=3)

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian3D"
  params[:numProfiles] = floor(Int64, N)
  params[:numSamplingPerProfile] = N
  params[:numSlices] = 8

  acqData = simulation( real(x), params )

  # reco

  x_approx = vec(reconstruct("direct", acqData; reconSize = (N,N,8), arrayType))
  @test (norm(vec(x)-vec(x_approx))/norm(vec(x))) < 1e-2
end

# test CS reco
function testCSReco(N=32,redFac=1.1;sampling="poisson",arrayType = Array)
  # image
  x = shepp_logan(N)

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian"
  params[:numProfiles] = floor(Int64, N)
  params[:numSamplingPerProfile] = N

  acqData = simulation(x, params)
  Random.seed!(1234)
  acqData = sample_kspace(acqData, redFac, sampling, calsize=5, profiles=false)
  acqData = addNoise(acqData,25.0)

  # reco

  x_approx = reconstruct("standard", acqData; reconSize = (N,N), sparseTrafo = "Wavelet", penalties = [L1(0.0005)],
                         solver = "ADMM", iterations = 1000, rho = 1.0e-1, arrayType)
  @test (norm(vec(x)-vec(x_approx))/norm(vec(x))) < 1e-1
end

function testCSRecoMultCoil(N=32;type = ComplexF64,arrayType = Array)
  # image
  x = shepp_logan(N)
  smaps = birdcageSensitivity(32,2,3.0)
  smaps[:,:,:,1] = 10*smaps[:,:,:,1]

  # convert to type
  x = convert.(type,x)
  smaps = convert.(type,smaps)

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "SpiralVarDens"
  params[:numProfiles] = floor(Int64, N/4)
  params[:numSamplingPerProfile] = 2*N
  params[:senseMaps] = smaps

  acqData = simulation(x, params)
  @test(typeof(acqData.kdata[1,1,1][1])==type)

  # reco

  x_approx = reshape( reconstruct("standard", acqData; reconSize = (N,N), penalties = [TV(0.001; dims = (:x, :y))],
                                  solver = "ADMM", iterations = 100, rho = 1.0e-1, absTol = 1.e-5, relTol = 1.e-4,
                                  arrayType), 32,32,2)

  @test(typeof(x_approx[1])==type)

  err1 = norm(vec(smaps[:,:,1,1]) .* vec(x)-vec(x_approx[:,:,1]) )/norm(vec(smaps[:,:,1,1]) .* vec(x))
  err2 = norm(vec(smaps[:,:,1,2]) .* vec(x)-vec(x_approx[:,:,2]) )/norm(vec(smaps[:,:,1,2]) .* vec(x))

  @test err1 < 1.1e-1
  @test err2 < 1.1e-1 # This error increased. Why?
end

# test CSSense Reco
function testCSSenseReco(N=32,redFac=1.1;arrayType = Array)
  # image
  x = shepp_logan(N)

  # coil sensitivites
  sensMaps = zeros(ComplexF64,N*N,2,1)
  sensMaps[1:floor(Int64, N*N/2),1,1] .= 1.0
  sensMaps[floor(Int64, N*N/2)+1:end,2,1] .= 1.0

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian"
  params[:numProfiles] = floor(Int64, N)
  params[:senseMaps] = reshape(sensMaps,N,N,1,2)
  params[:numSamplingPerProfile] = N

  acqData = simulation(x,params)
  Random.seed!(1234)
  acqData = sample_kspace(acqData, redFac, "poisson", calsize=5)

  # reco

  x_approx = vec(reconstruct("multiCoil", acqData; senseMaps = reshape(sensMaps,N,N,1,2), reconSize = (N,N),
                             sparseTrafo = "Wavelet", penalties = [L1(0.0005)], solver = "ADMM", iterations = 1000,
                             rho = 1.0e-1, absTol = 1.e-5, relTol = 1.e-4, arrayType))
  @test (norm(vec(x)-x_approx)/norm(vec(x))) < 1e-1
end

function testCSRecoMultiCoilCGNR(;N=32,redFac=1.1,type = ComplexF32,arrayType = Array)
  x = shepp_logan(N)

  # coil sensitivites
  sensMaps = zeros(ComplexF64,N*N,2,1)
  sensMaps[1:floor(Int64, N*N/2),1,1] .= 1.0
  sensMaps[floor(Int64, N*N/2)+1:end,2,1] .= 1.0

  # convert to type
  x = convert.(type,x)
  sensMaps = convert.(type,sensMaps)

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian"
  params[:numProfiles] = floor(Int64, N)
  params[:senseMaps] = reshape(sensMaps,N,N,1,2)
  params[:numSamplingPerProfile] = N

  acqData = simulation(x,params)
  Random.seed!(1234)
  acqData = sample_kspace(acqData, redFac, "poisson", calsize=5)

  # reco

  x_approx = vec(reconstruct("multiCoil", acqData; senseMaps = reshape(sensMaps,N,N,1,2), reconSize = (N,N),
                             penalties = [L2(1.e-3)], solver = "CGNR", iterations = 1, relTol = 1.e-4, arrayType))
  # This test is expected to have a higher error since CGNR with CS will not work
  # We still keep this test since it revealed the issue #110
  @test (norm(vec(x)-x_approx)/norm(vec(x))) < 2e-1
end

# Encoding operators of your own
function testCSRecoEncodingOps(N=32; arrayType = Array)
  x = ComplexF32.(shepp_logan(N))
  sensMaps = zeros(ComplexF32, N*N, 2, 1)
  sensMaps[1:div(N*N, 2), 1, 1] .= 1
  sensMaps[div(N*N, 2)+1:end, 2, 1] .= 1
  senseMaps = reshape(sensMaps, N, N, 1, 2)

  params = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian", :numProfiles => N,
                             :numSamplingPerProfile => N, :senseMaps => senseMaps)
  acqData = simulation(x, params)
  Random.seed!(1234)
  acqData = sample_kspace(acqData, 1.1, "poisson", calsize=5)

  settings = (; reconSize = (N, N), solver = "CGNR", penalties = [L2(1.f-3)], iterations = 5)
  for (name, ops, coils) in (("standard", encodingOps_simple(acqData, (N, N)), (;)),
                             ("multiCoil", encodingOps_parallel(acqData, (N, N), senseMaps), (; senseMaps)))
    run(ops, arrayType) = reconstruct(name, acqData; settings..., coils..., arrayType,
                                      encodingParams = CustomEncodingParameters(; encodingOps = reshape(ops, :, 1)))
    x_cpu = run(ops, Array)
    x_approx = run(map(op -> adapt(arrayType, op), ops), arrayType)
    @test Array(x_approx) ≈ Array(x_cpu) rtol = 2f-4
  end
end

function testOffresonanceReco(N = 128; accelMethod="nfft",arrayType = Array)

  I = shepp_logan(N)
  I = circularShutterFreq!(I,1)
  cmap = 1im*quadraticFieldmap(N,N,125*2pi)

  # simulation parameters
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Spiral"
  params[:numProfiles] = 1
  params[:numSamplingPerProfile] = N*N
  params[:windings] = div(N,2)
  params[:AQ] = 3.0e-2
  params[:correctionMap] = cmap[:,:,1]

  # do simulation
  acqData = simulation(I, params)

  # reco parameters

  Ireco = reconstruct("standard", acqData; penalties = [L2(0.0)], iterations = 3, solver = "ADMM", reconSize = (N,N),
                      correctionMap = cmap, method = accelMethod, arrayType)

  @test (norm(vec(I)-vec(Ireco))/norm(vec(I))) < 1e-1
end

function testSENSEReco(N = 64, T = ComplexF64;arrayType = Array)
  numCoils = 8
  I = T.(shepp_logan(N))
  I = circularShutterFreq!(I,1)

  coilsens = T.(birdcageSensitivity(N, 8, 1.5))

  # simulation parameters
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Spiral"
  params[:numProfiles] = 1
  params[:numSamplingPerProfile] = div(N*N,2)
  params[:windings] = div(N,4)
  params[:AQ] = 3.0e-2
  params[:senseMaps] = coilsens

  # do simulation
  acqData = simulation(I, params)

  # reco parameters

  Ireco = reconstruct("multiCoil", acqData; reconSize = (N,N), penalties = [L2(0.0)], iterations = 50,
                      solver = "CGNR", senseMaps = coilsens, arrayType)

  @test (norm(vec(I)-vec(Ireco))/norm(vec(I))) < 1e-1
end

function testSENSEnoiseUnCorr(N = 64, T = ComplexF64;arrayType = Array)
  numCoils = 8
  R = 4
  Img = T.(shepp_logan(N))
  coilsens = T.(birdcageSensitivity(N, numCoils, 1.5))

  # simulation parameters
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian"
  params[:numProfiles] = div(N,R)
  params[:numSamplingPerProfile] = N
  params[:senseMaps] = coilsens

  # do simulation
  acqData = simulation(Img, params)

  # Generate correlated noise
  psi = Matrix{Complex{Float64}}(I, numCoils, numCoils)
  psi[2:numCoils,1] .= 1
  noise = randn(Complex{Float64}, (2*N, numCoils))
  noise = noise * psi

  # add noise correlation to data
  noise_data = randn(Complex{Float64}, (N, div(N,R), numCoils))
  noise_data = reshape(noise_data, (N .* div(N,R), numCoils)) * psi
  acqData.kdata[1,1,1] = acqData.kdata[1,1,1] .+ noise_data

  # reco parameters

  Ireco = reconstruct("multiCoil", acqData; senseMaps = coilsens, reconSize = (N,N), penalties = [L2(0.0)],
                      iterations = 150, solver = "CGNR", arrayType)

  IrecoUnCorr = reconstruct("multiCoil", acqData; senseMaps = coilsens, reconSize = (N,N), penalties = [L2(0.0)],
                            iterations = 150, solver = "CGNR", arrayType, noiseData = noise)

  @test (norm(vec(Img)-vec(Ireco))/norm(vec(Img)-vec(IrecoUnCorr))) > 1
end

function testOffresonanceSENSEReco(N = 64;arrayType = Array)
  numCoils = 8
  I = shepp_logan(N)
  I = circularShutterFreq!(I,1)

  coilsens = birdcageSensitivity(N, 8, 1.5)
  cmap = 1im*quadraticFieldmap(N,N,125*2pi)

  # simulation parameters
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Spiral"
  params[:numProfiles] = 1
  params[:numSamplingPerProfile] = div(N*N,2)
  params[:windings] = div(N,4)
  params[:AQ] = 3.0e-2
  params[:senseMaps] = coilsens
  params[:correctionMap] = cmap[:,:,1]

  # do simulation
  acqData = simulation(I, params)

  # reco parameters

  Ireco = reconstruct("multiCoil", acqData; reconSize = (N,N), penalties = [L2(0.0)], iterations = 3,
                      solver = "ADMM", senseMaps = coilsens, correctionMap = cmap, arrayType)

  @test (norm(vec(I)-vec(Ireco))/norm(vec(I))) < 1.6e-1
end

function testSenseMultiEcho(N=32,T = ComplexF32;arrayType = Array)
  # image
  x = T.(shepp_logan(N))
  rmap = 20.0*ones(N,N)

  coilsens = T.(birdcageSensitivity(N, 8, 1.5))

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian"
  params[:numProfiles] = floor(Int64, N)
  params[:numSamplingPerProfile] = N
  params[:r2map] = rmap
  params[:T_echo] = [2.e-2, 4.e-2]
  params[:seqName] = "ME"
  params[:refocusingAngles] = Float64[pi,pi]
  params[:senseMaps] = coilsens

  acqData = simulation( real(x), params )

  x_approx = reshape(reconstruct("multiCoil", acqData; reconSize = (N,N), penalties = [L2(1.e-3)], iterations = 1,
                                 solver = "CGNR", senseMaps = reshape(coilsens,N,N,1,8), arrayType),N,N,:)

  # Reco multiCoilMultiEcho

  x_approx2= reshape(reconstruct("multiCoilMultiEcho", acqData; reconSize = (N,N), penalties = [L2(1.e-3)],
                                 iterations = 1, solver = "CGNR", senseMaps = reshape(coilsens,N,N,1,8)),N,N,:)

  relErrorEcho1 = norm(x_approx - x_approx2)/norm(x_approx)
  @test relErrorEcho1 < 1e-6
end

function testSenseMultiEchoMeasCoils(N=32;T = ComplexF32,arrayType = Array)
    # image
    x = T.(shepp_logan(N))
    rmap = 20.0*ones(N,N)

    coilsens = T.(measured2DSensitivity(N, 8))

    # simulation
    params = Dict{Symbol, Any}()
    params[:simulation] = "fast"
    params[:trajName] = "Cartesian"
    params[:numProfiles] = floor(Int64, N)
    params[:numSamplingPerProfile] = N
    params[:r2map] = rmap
    params[:T_echo] = [2.e-2, 4.e-2]
    params[:seqName] = "ME"
    params[:refocusingAngles] = Float64[pi,pi]
    params[:senseMaps] = coilsens

    acqData = simulation( real(x), params )

    x_approx = reshape(reconstruct("multiCoil", acqData; reconSize = (N,N), penalties = [L2(1.e-3)], iterations = 1,
                                   solver = "CGNR", senseMaps = reshape(coilsens,N,N,1,8), arrayType),N,N,:)

    # Reco multiCoilMultiEcho

    x_approx2= reshape(reconstruct("multiCoilMultiEcho", acqData; reconSize = (N,N), penalties = [L2(1.e-3)],
                                   iterations = 1, solver = "CGNR", senseMaps = reshape(coilsens,N,N,1,8), arrayType),N,N,:)

    relErrorEcho1 = norm(x_approx - x_approx2)/norm(x_approx)
    @test relErrorEcho1 < 1e-6
end

function testRecoMultiEcho(N=32;arrayType = Array)
  # image
  x = ComplexF64.(shepp_logan(N))
  rmap = 20.0*ones(N,N)

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian"
  params[:numProfiles] = floor(Int64, N)
  params[:numSamplingPerProfile] = N
  params[:r2map] = rmap
  params[:T_echo] = [2.e-2, 4.e-2]
  params[:seqName] = "ME"
  params[:refocusingAngles] = Float64[pi,pi]

  acqData = simulation( real(x), params )

  x_approx = reshape(reconstruct("direct", acqData; reconSize = (N,N)),N,N,2)

  relErrorEcho1 = norm(exp(-20.0*2.e-2)*x - x_approx[:,:,1])/norm(exp(-20.0*2.e-2)*x)
  @test relErrorEcho1 < 1e-3
  relErrorEcho2 = norm(exp(-20.0*4.e-2)*x - x_approx[:,:,2])/norm(exp(-20.0*4.e-2)*x)
  @test relErrorEcho2 < 1e-3

  # Reco multiEcho

  x_approx2 = reshape(reconstruct("multiEcho", acqData; reconSize = (N,N), penalties = [L2(1.e-3)], iterations = 1,
                                  solver = "CGNR", arrayType),N,N,:)

  relErrorEcho3 = norm(x_approx - x_approx2)/norm(x_approx)
  @test relErrorEcho3 < 1e-3
end

function testCSReco3d(N=128;arrayType = Array)
  sh = ComplexF64.(shepp_logan(N))
  I = cat(sh,0.9*sh,0.8*sh,0.7*sh,0.6*sh,0.5*sh,0.4*sh,0.3*sh,dims=3)
  I = permutedims(I,[3,1,2])

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian3D"
  params[:numProfiles] = floor(Int64, N)
  params[:numSamplingPerProfile] = 8
  params[:numSlices] = N

  acqData = simulation( real(I), params )
  Random.seed!(1234)
  acqData = sample_kspace(acqData,1.5,"poisson",calsize=15)

  # 3d reco

  Ireco = reconstruct("standard", acqData; reconSize = (8,N,N), sparseTrafo = "Wavelet", penalties = [L1(0.0005)],
                      solver = "ADMM", iterations = 1000, rho = 1.0e-1, absTol = 1.e-4, relTol = 1.e-4, arrayType)

  @test (norm(vec(I)-vec(Ireco))/norm(vec(I))) < 2e-1
end

function testCSSenseReco3d(N=128;arrayType = Array)
  sh = ComplexF64.(shepp_logan(N))
  I = cat(sh,0.9*sh,0.8*sh,0.7*sh,0.6*sh,0.5*sh,0.4*sh,0.3*sh,dims=3)
  I = permutedims(I,[3,1,2])

  sensMaps = zeros(ComplexF64,8,N*N,2)
  sensMaps[:,1:floor(Int64, N*N/2),1] .= 1.0
  sensMaps[:,floor(Int64, N*N/2)+1:end,2] .= 1.0

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Cartesian3D"
  params[:numProfiles] = floor(Int64, N)
  params[:numSamplingPerProfile] = 8
  params[:numSlices] = N
  params[:senseMaps] = reshape(sensMaps,8,N,N,2)

  acqData = simulation( real(I), params )
  Random.seed!(1234)
  acqData = sample_kspace(acqData,4.0,"poisson",calsize=15)

  # 3d reco

  Ireco = reconstruct("multiCoil", acqData; senseMaps = reshape(sensMaps,8,N,N,2), reconSize = (8,N,N),
                      sparseTrafo = "Wavelet", penalties = [L1(0.0005)], solver = "ADMM", iterations = 1000,
                      rho = 1.0e-1, absTol = 1.e-5, relTol = 1.e-4, arrayType)

  @test (norm(vec(I)-vec(Ireco))/norm(vec(I))) < 1e-1
end

function testRegridding(N=64;arrayType = Array)

  # image
  x = shepp_logan(N)

  # simulation
  params = Dict{Symbol, Any}()
  params[:simulation] = "fast"
  params[:trajName] = "Radial"
  params[:numProfiles] = round(Int64,1.25*N)
  params[:numSamplingPerProfile] = round(Int64,1.25*N)

  acqDataRad = simulation(x, params)

  params[:trajName] = "Cartesian"
  params[:numProfiles] = N
  params[:numSamplingPerProfile] = N
  acqDataCart = simulation(x, params)

  # regridding
  acqDataReg = regrid(acqDataRad,(N,N))
  # cartesian reconstruction

  x_reg = collect(reshape(reconstruct("standard", acqDataReg; reconSize = (N,N), solver = "CGNR",
                                      penalties = [L2(0.0)], iterations = 3, arrayType),N,N))
  circularShutter!(x_reg)
  x_rad = collect(reshape(reconstruct("standard", acqDataRad; reconSize = (N,N), solver = "CGNR",
                                      penalties = [L2(0.0)], iterations = 3, arrayType),N,N))
  circularShutter!(x_rad)

  k_reg = reshape(acqDataReg.kdata[1],N,N)
  k_cart = reshape(acqDataCart.kdata[1],N,N)
  circularShutter!(k_reg)
  circularShutter!(k_cart)

  @test (norm(vec(k_cart)-vec(k_reg))/norm(vec(k_cart))) < 1e-1
  @test (norm(vec(x_rad).-vec(x_reg))/norm(vec(x_rad))) < 1e-2
end

function testReco(N=32;arrayType = Array)
    @testset "Reconstructions: $arrayType" begin
        @testset "MultiEcho" begin
            @testset testRecoMultiEcho(;arrayType)
            @testset testSenseMultiEcho(N;arrayType)
            @testset testSenseMultiEchoMeasCoils(N;arrayType)
        end

        @testset "Convert k-space" begin
            @testset "K-Space" testConvertKspace(;arrayType)
            @testset "K-Space 3D" testConvertKspace3D(;arrayType)
        end

        @testset "Gridding" begin
            @testset "Gridding" testGriddingReco(;arrayType)
            @testset "Gridding 3D" testGriddingReco3d(;arrayType)
            @testset "Regridding" testRegridding(;arrayType)
        end

        @testset "CS" begin
            sampling = ["random", "poisson", "vdPoisson"] # "lines"
            @testset "Sampling" for samp in sampling
                testCSReco(sampling=samp;arrayType)
            end
            @testset "MultiCoil F64" testCSRecoMultCoil(type = ComplexF64;arrayType)
            @testset "MultiCoil F32" testCSRecoMultCoil(type = ComplexF32;arrayType)
            @testset "Sense" testCSSenseReco(;arrayType)
            @testset "3D" testCSReco3d(;arrayType)
            @testset "Sense 3D" testCSSenseReco3d(;arrayType)
            @testset "Multi Coil CGNR" testCSRecoMultiCoilCGNR(type = ComplexF64;arrayType)
            @testset "Multi Coil CGNR" testCSRecoMultiCoilCGNR(type = ComplexF32;arrayType)
            @testset "Encoding Ops" testCSRecoEncodingOps(;arrayType)
        end

        @testset "off-resonance" begin
            accelMethods = ["nfft", "hist", "leastsquare"]
            for a in accelMethods
                !Sys.iswindows() && testOffresonanceReco(accelMethod=a;arrayType)
                !Sys.iswindows() && testOffresonanceSENSEReco(;arrayType)
            end
        end

        @testset "SENSE" begin
            @testset "SENSE F32" testSENSEReco(64, ComplexF32;arrayType)
            @testset "SENSE F64" testSENSEReco(64, ComplexF64;arrayType)
            @testset "SENSE F64 Uncorr" testSENSEnoiseUnCorr(64, ComplexF64;arrayType)
        end
    end
end

for arrayType in arrayTypes 
  testReco(;arrayType)
end