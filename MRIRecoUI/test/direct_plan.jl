using Test, LinearAlgebra
# Run directly from the root to exercise the embedded UI, or from runtests.jl
# to exercise the engine resolved by the standalone project.
if !isdefined(@__MODULE__, :MRIRecoUI)
    if "--integrated" in ARGS
        import MRIReco
        const MRIRecoUI = MRIReco._ui_module()
    else
        import MRIRecoUI
    end
end
isdefined(MRIRecoUI,:Phantom) || MRIRecoUI.include(joinpath(@__DIR__,"../src/phantom.jl"))

@testset "R02 direct CPU routes" begin
    P = MRIRecoUI.Phantom
    C = P.RecoContract
    M = P.MRIReco
    plans = isdefined(M,:MRIRecoPlan)
    if "--integrated" in ARGS
        @test plans
    end
    if plans
        first_algo = C.direct_algorithm((16,12))
        @test first_algo !== C.direct_algorithm((16,12))
        @test first_algo.parameter.reconSize == (16,12)
        @test first_algo.parameter.arrayType === Array
        @test isnothing(first_algo.parameter.weights)
        @test isnothing(first_algo.parameter.cmap)
    end
    matrix(n,nc,z) = ComplexF32[(1+0.03c+0.001j)*cis(0.012j*c+0.37z) for j in 1:n,c in 1:nc]
    rel(x,y) = norm(x-y)/norm(y)
    for (dims,nc,nz) in (((16,12),1,3),((16,12),15,1),((16,12),21,1),((16,12,4),2,1))
        tr = length(dims)==3 ? M.CartesianTrajectory3D(Float32,12,16;numSlices=4) :
                              M.CartesianTrajectory(Float32,12,16)
        data = [matrix(prod(dims),nc,z) for _ in 1:1,z in 1:nz,_ in 1:1]
        a = C.acquisition(tr,data,dims;fov=(160.,120.,40.))
        @test C.request(a).route==(plans ? :plan : :dictionary)
        old = parent(M.reconstruction(a,Dict{Symbol,Any}(:reco=>"direct",:reconSize=>dims)))
        x = C.native_direct(a)
        @test size(x)==(16,12,length(dims)==3 ? 4 : nz,1,nc,1)
        @test rel(x,old)<=1e-6
        @test rel(sqrt.(sum(abs2,x;dims=5)),sqrt.(sum(abs2,old;dims=5)))<=1e-6
        @test M.encodingSize(a)==dims
        @test M.fieldOfView(a)==(160.,120.,40.)
        @test_throws ErrorException C.native_direct(a;checked_density=true)
        @info "R02 Cartesian" dims nc nz error=rel(x,old)
    end
    for circular in (false,true), family in ("radial","spiral")
        dims = (24,16)
        (;nodes,ns,np) = P.lab_nodes((;family,factor=8))
        tr = M.Trajectory(nodes,np,ns;circular,AQ=ns*2e-6)
        signal = matrix(ns*np,3,1)
        a = C.acquisition(tr,reshape([signal],1,1,1),dims;fov=(120.,80.,5.))
        times = copy(tr.times)
        @test C.request(a).route==(plans ? :plan : :dictionary)
        @test C.request(a;checked_density=true).route==:checked_adjoint
        direct = C.native_direct(a)
        events = String[]
        calls = Ref(0)
        density(acq,grid) = (calls[]+=1; M.samplingDensity(acq,grid))
        checked = C.checked_adjoint(a,dims,event->push!(events,event),density)
        @test calls[]==1
        @test events==["adjoint"]
        @test tr.times==times && M.isCircular(tr)==circular
        @test size(checked)==size(direct)==(24,16,1,1,3,1)
        @test rel(checked,direct)<=2e-4
        @test rel(sqrt.(sum(abs2,checked;dims=5)),sqrt.(sum(abs2,direct;dims=5)))<=2e-4
        @test all(iszero,checked[1,1,:,:,:,:])==circular
        for invalid in (0,-1,NaN,Inf,1+im)
            bad = fill(ComplexF32(invalid),ns*np)
            @test_throws ErrorException C.checked_adjoint(a,dims,identity,(_,_) -> [bad])
        end
        @test_throws ErrorException C.checked_adjoint(a,dims,identity,(_,_) -> [ComplexF32[1]])
        @info "R02 non-Cartesian" family circular error=rel(checked,direct)
    end
    recipe = MRIRecoUI.julia_recipe("R02";lab=(;family="radial",factor=8,noise=0,seed=42))
    @test occursin("MRIRecoPlan",recipe)
    @test !occursin("reconstruction_direct(",recipe)
    target=Base.include_string(MRIRecoUI,"module DirectPlanRecipe end")
    Base.include_string(target,recipe)
    @test size(target.volume)==(128,128,5)
end
