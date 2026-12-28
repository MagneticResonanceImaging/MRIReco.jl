using Test, MRIRecoUI
isdefined(MRIRecoUI,:Phantom) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","phantom.jl"))
@testset "R01 preparation, dispatch and results" begin
    P = MRIRecoUI.Phantom
    C = P.RecoContract
    M = P.MRIReco
    dims = (16,12)
    tr = M.CartesianTrajectory(Float32,12,16)
    signal = reshape(ComplexF32[cis(0.08i) for i in 1:384],192,2)
    data = reshape([signal],1,1,1)
    a = C.acquisition(tr,data,dims;fov=(160.,120.,5.))
    r = C.request(a;channels=(5,12),options=[:reconSize=>dims,:device=>:cpu])
    @test r.channels==(5,12)
    @test r.route==(isdefined(M,:MRIRecoPlan) ? :plan : :dictionary)
    @test C.execute(identity,r)===a
    @test size(C.native_direct(a))==(16,12,1,1,2,1)
    @test_throws ErrorException C.acquisition(tr,data,reverse(dims);fov=(160.,NaN,5.))
    @test_throws ErrorException C.acquisition(tr,reshape([permutedims(signal)],1,1,1),dims)
    @test_throws ErrorException C.request(a;channels=(5,5))
    @test_throws ErrorException C.request(a;method=Symbol("../direct.toml"))
    calls = Ref(0)
    countcall(x) = (calls[]+=1)
    for bad in ([:bogus=>1],[:device=>:cuda],[:reconSize=>reverse(dims)],
                [:method=>:direct,:method=>:direct],[:weights=>[2 .* w for w in M.samplingDensity(a,dims)]])
        @test_throws ErrorException C.execute(countcall,C.request(a;options=bad))
    end
    @test_throws ErrorException C.execute(countcall,r;current=()->false)
    @test_throws ErrorException C.execute(countcall,r,:cuda)
    @test calls[]==0
    @test_throws ErrorException C.execute(countcall,r;current=()->calls[]==0)
    @test calls[]==1
    @test_throws ErrorException C.result(zeros(Float32,2,2,1))
    @test_throws ErrorException C.result(fill(ComplexF32(NaN),2,2,1))
    @test size(C.result(P.reconstruct_stack().volume))==(128,128,5)
    tr3 = M.CartesianTrajectory3D(Float32,12,16;numSlices=3)
    a3 = C.acquisition(tr3,reshape([repeat(signal,3,1)],1,1,1),(16,12,3))
    @test size(C.native_direct(a3))==(16,12,3,1,2,1)
    recipe = MRIRecoUI.julia_recipe("synthetic")
    @test !occursin("include(",recipe)
    @test occursin("MRIReco.reconstruction(",recipe)
    Base.include_string(Module(:RecipeCheck),recipe)
end
