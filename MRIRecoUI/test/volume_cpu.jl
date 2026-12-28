using Test, MRIRecoUI
isdefined(MRIRecoUI,:Phantom) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","phantom.jl"))

# Independent centered 3D DFT for small reference problems. No density compensation.
function reference3d(image,nodes)
    grid=size(image)
    length(image)*size(nodes,2)<=10_000_000 || error("Reference problem too large")
    center=grid .÷ 2 .+ 1
    [sum(ComplexF64(image[i])*cispi(-2*sum(Float64(nodes[d,j])*(i[d]-center[d]) for d in 1:3))
         for i in CartesianIndices(image)) for j in axes(nodes,2)]
end

@testset "V00 CPU encoding references" begin
    M=MRIRecoUI.Phantom.MRIReco
    B=M.MRIBase
    grid=(16,12,8)
    x=zeros(ComplexF32,grid)
    x[5,3,6]=1+0.5im
    x[8,8,4]=-0.3im
    x[12,4,3]=0.4
    tr=M.CartesianTrajectory3D(Float32,grid[2],grid[1];numSlices=grid[3])
    V=MRIRecoUI.Volume3D
    g=V.Geometry(grid,(160.,144.,64.))
    key=V.Group(acquisition=1)
    samples=reference3d(x,B.kspaceNodes(tr))
    rows=[V.Readout(ordinal=j,readout=j%grid[2],partition=j÷grid[2],
                    offset=j*grid[1]+1,count=grid[1],center=grid[1]÷2)
          for j in 0:grid[2]*grid[3]-1]
    block=V.Block(key,g,[15],rows,reshape(ComplexF32.(samples),:,1),V.Cartesian(),
                  V.Provenance(source=:grid,raw_units=:grid))
    @test all(V.acquired_mask(block))
    @test hcat([V.coordinates(block,i) for i in eachindex(rows)]...)≈B.kspaceNodes(tr) rtol=1e-6
    acq=M.AcquisitionData([tr],reshape([block.signal],1,1,1);
                          encodingSize=grid,fov=(160.,144.,64.))
    params=Dict{Symbol,Any}(:reco=>"direct",:reconSize=>grid)
    recover()=reshape(Array(parent(M.reconstruction(acq,params))),grid)
    relative(a,b)=sqrt(sum(abs2,a-b)/sum(abs2,b))
    err=relative(recover(),x)
    @test err<2e-5
    @test argmax(abs.(recover()))==CartesianIndex(5,3,6)
    runs=[@timed recover() for _ in 1:5]
    @info "Warm Cartesian CPU baseline" grid err seconds=sort([r.time for r in runs])[3] allocated=sort([r.bytes for r in runs])[3]

    nodes=Float32[0.39sin(0.37j*d+0.13d) for d in 1:3,j in 1:128]
    rows=[V.Readout(ordinal=j,readout=j,offset=j*16+1,count=16) for j in 0:7]
    expected=reference3d(x,nodes)
    arbitrary=V.Block(key,g,[15],rows,reshape(ComplexF32.(expected),:,1),
                      V.Explicit(:other,nodes),V.Provenance(source=:generated,raw_units=:cycles_per_voxel))
    free=M.Trajectory(arbitrary.sampling.xyz,8,16;circular=false)
    raw=reshape([arbitrary.signal],1,1,1)
    obj=M.AcquisitionData([free],raw;encodingSize=grid,fov=(160.,144.,64.))
    op=only(M.encodingOps_simple(obj,grid;slice=1,S=Vector{ComplexF32}))
    encoded=op*vec(x)
    forward_error=relative(encoded,expected)
    y=ComplexF32[cis(0.19j) for j in 1:128]
    lhs=sum(conj.(encoded).*y)
    rhs=sum(conj.(vec(x)).*(adjoint(op)*y))
    adjoint_error=abs(lhs-rhs)/max(abs(lhs),abs(rhs),eps(Float32))
    @info "3D NUFFT" forward_error adjoint_error
    @test forward_error<1e-3
    @test adjoint_error<1e-4
end
