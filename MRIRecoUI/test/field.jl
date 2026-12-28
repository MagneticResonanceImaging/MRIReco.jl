using Test
if !isdefined(@__MODULE__,:MRIRecoUI)
    include("../src/worker_bootstrap.jl")
end
for (name,file) in ((:Phantom,"phantom"),(:Coils,"coils"),(:SenseSolver,"sense_solver"))
    isdefined(MRIRecoUI,name) || MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end

@testset "MRIRecoUI M15" begin
    U = MRIRecoUI
    S = U.SenseSolver
    M = S.M
    opt = (nx=2,ny=2,dwell=10.0,samples=2)
    knobs = "0.0001|0.15|1e-6|0"
    prefix = knobs*"|csv|Hz|-1|1|registered|1|"
    csv = "2,2,X-right,Y-down,Hz,1/s\n0,0,0,0\n1,0,10,2\n0,1,-20,0\n1,1,30,0\n"
    model = U.field_config(prefix*csv,opt)
    @test model.controls.rho==0.15f0
    @test model.map[2,1] ≈ 2-20pi*im
    @test model.map[1,2] ≈ 40pi*im
    @test U.field_config(knobs*"|uniform|rad/s|1|0|registered|1|10,2",opt).map==fill(2+10im,2,2)
    for wrong in ("X-left","3,2","rad/s","msec","1,1,0,0","NaN","-1")
        token = Dict("X-left"=>"X-right","3,2"=>"2,2","rad/s"=>"Hz","msec"=>"1/s",
            "1,1,0,0"=>"0,0,0,0","NaN"=>"30","-1"=>"2\n0,1")[wrong]
        @test_throws Exception U.field_config(prefix*replace(csv,token=>wrong),opt)
    end
    @test_throws Exception U.field_config(prefix*csv,(;opt...,dwell=0.0))
    @test_throws Exception U.field_config(replace(prefix,"registered"=>"unknown")*csv,opt)
    @test_throws Exception U.field_config("NaN|0.1|0.01|0",opt)
    @test_throws Exception U.field_config(prefix*csv*csv,opt)
    f = U.Coils.training(32,24,4)
    images = f.source .* f.truth
    acq = S.cartesian(images)
    zeroField = (map=zeros(ComplexF32,32,24),echo=16,dwell=100.0)
    baseline = S.direct(acq,nothing).output
    @test S.direct(acq,zeroField).output == baseline
    for tv in (nothing,(cg=3,inner=4))
        @test S.solve(acq,f.truth,3,0.001;tv,field=zeroField).output ≈ S.solve(acq,f.truth,3,0.001;tv).output
    end
    # Independently corrupt the Fourier samples by one readout pixel of phase.
    freq = 1/(32*100e-6)
    tr = M.trajectory(acq)
    times = repeat(Float32.((-16:15).*100e-6),24)
    signal = M.multiCoilData(acq,1,1)
    data = reshape(signal,:,4) .* cis.(-Float32(2pi*freq).*times)
    noisy = M.AcquisitionData([tr],reshape([data],1,1,1);encodingSize=(32,24))
    pos = (;zeroField...,map=fill(ComplexF32(2pi*freq*im),32,24))
    neg = (;pos...,map= -pos.map)
    @test S.direct(noisy,pos).output ≈ baseline rtol=2f-5
    @test !(S.direct(noisy,neg).output ≈ baseline)
    @test S.solve(noisy,f.truth,5,0;field=pos).output ≈ f.source rtol=2f-5
    spatial = (;zeroField...,map=ComplexF32[2+im*10i for i in 1:32,j in 1:24])
    a = S.direct(acq,spatial).output
    @test all(isfinite,a) && !(a ≈ baseline)
    b = S.solve(acq,f.truth,3,0.001;field=spatial).output
    @test all(isfinite,b)
    nodes = zeros(Float32,2,16,30)
    for i in 1:16,j in 1:30
        nodes[:,i,j] .= (cospi(j/15),sinpi(j/15)).*(0.45*((i-1)/15)^2)
    end
    t = (;np=30,ns=16,count=480,dwell=10.0,radialBlock=nothing)
    radial = S.radial((;signal=ComplexF32[cis(i*j/100) for i in 1:480,j in 1:4],nodes,t,
                       dims=(32,24),fov=(160.,120.,5.)))
    field = (;spatial...,echo=0,dwell=t.dwell)
    refs = [S.solve(radial,f.truth,3,0.002;tv,field).output for tv in (nothing,(cg=2,inner=3))]
    @test all(x->all(isfinite,x) && iszero(x[1,1]),refs)
    @test S.direct(radial,(;field...,map=zero(field.map))).output ≈ S.direct(radial,nothing).output
    if get(ENV,"MRIUI_TEST_GPU","")=="1"
        isdefined(@__MODULE__,:use_cuda_environment) || include("../cuda/environment.jl")
        use_cuda_environment()
        isdefined(@__MODULE__,:CUDADirect) || include("../cuda/direct.jl")
        CUDADirect.CUDA.allowscalar(false)
        @test S.direct(noisy,pos;gpu=CUDADirect).output ≈ baseline rtol=2f-5
        @test S.direct(acq,spatial;gpu=CUDADirect).output ≈ a rtol=2f-3
        @test S.solve(acq,f.truth,3,0.001;field=spatial,gpu=CUDADirect).output ≈ b rtol=2f-3
        for (ref,tv) in zip(refs,(nothing,(cg=2,inner=3)))
            @test S.solve(radial,f.truth,3,0.002;tv,field,gpu=CUDADirect).output ≈ ref rtol=2f-3
        end
    end
end
