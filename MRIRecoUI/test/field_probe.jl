# Diagnostic for the installed engine. Never promote a backend from this probe alone.
using LinearAlgebra, Random
include("../src/worker_bootstrap.jl")
for file in ("phantom","coils","sense_solver")
    MRIRecoUI.include(joinpath(@__DIR__,"../src",file*".jl"))
end
if get(ENV,"MRIUI_TEST_CUDA","")=="1"
    use_cuda_environment()
    include("../cuda/direct.jl")
    CUDADirect.CUDA.allowscalar(false)
end
function probe(D,options)
    S = MRIRecoUI.SenseSolver
    M = S.M
    grid = (32,24)
    f = MRIRecoUI.Coils.training(grid...,4)
    tr = M.trajectory(f.acq)
    field = (;map=ComplexF32[2+im*10i for i in 1:32,j in 1:24],echo=16,dwell=100.)
    cmap,_ = S.field_encoding(f.acq,field,D)
    storage = typeof(D{ComplexF32}(undef,0))
    base = only(M.encodingOps_simple(f.acq,grid;S=storage))
    op = only(M.encodingOps_simple(f.acq,grid;S=storage,correctionMap=cmap,options...))
    x = zeros(ComplexF32,grid)
    x[12,13]=1
    u = D(vec(x))
    y = D(randn(MersenneTwister(12),ComplexF32,prod(grid)))
    ref = Array(base*u).*exp.(-cmap[12,13].*tr.times)
    a = Array(op*copy(u))
    b = Array(op'*copy(y))
    err = norm(a-ref)/norm(ref)
    lhs,rhs = dot(a,Array(y)),dot(Array(u),b)
    adj = abs(lhs-rhs)/max(abs(lhs),abs(rhs))
    @info "Segmented field probe" D options err adj finite=all(isfinite,b)
end
for D in (get(ENV,"MRIUI_TEST_CUDA","")=="1" ? (Array,CUDADirect.C) : (Array,)), options in ((;),(;alpha=1.75,m=3.0))
    try
        probe(D,options)
    catch e
        @warn "Segmented field probe unavailable" D options exception=typeof(e)
    end
end
