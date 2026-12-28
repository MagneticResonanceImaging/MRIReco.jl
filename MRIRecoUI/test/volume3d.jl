using Test, MRIRecoUI
@testset "V00 normalized volume contracts" begin
    V=MRIRecoUI.Volume3D
    pose=V.Pose(((1.,0.,0.),(0.,1.,0.),(0.,0.,1.)),(-20.,-20.,-5.))
    g=V.Geometry((4,3,2),(40.,60.,10.);pose)
    @test V.spacing(g)==(10.,20.,5.)
    @test isnothing(V.Geometry(g.grid,g.fov_mm).pose)
    @test_throws ArgumentError V.Geometry((4,3,1),g.fov_mm)
    @test_throws ArgumentError V.Geometry(g.grid,(1.,0.,2.))
    @test_throws ArgumentError V.Pose(((1,0,0),(1,0,0),(0,0,1)),(0,0,0))
    group=V.Group(acquisition=1,echo=2,repetition=3,frame=4)
    a=V.Readout(ordinal=5,readout=1,partition=0,offset=1,count=4,center=3,discarded=(1,2))
    b=V.Readout(ordinal=2,readout=1,partition=1,offset=5,count=3,center=1,reversed=true)
    rows=[a,b]
    data=reshape(ComplexF32.(1:14),7,2)
    p=V.Provenance(source=:grid,raw_units=:grid,permutation=[2,1])
    adc=[-4.,-2.,0.,2.,6.,4.,2.]
    build(;key=group,ids=[20,3],r=rows,x=data,s=V.Cartesian(),meta=p,t=adc,dwell=2.)=
        V.Block(key,g,ids,r,x,s,meta;dwell_us=dwell,te_ms=1.5,adc_us=t)
    c=build()
    @test c.channels==[20,3]
    @test V.signalview(c,2)==data[5:7,:]
    @test Base.mightalias(V.signalview(c,1),data)
    @test V.source_rows(c)[V.canonical_rows(c)]==[1,2]
    @test V.coordinates(c,1)[:,3]==[0,0,-0.5]
    @test V.coordinates(c,2)[:,2]==zeros(3)
    @test count(V.acquired_mask(c))==7
    @test !V.acquired_mask(c)[1,2,2]
    @test_throws ArgumentError V.acquired_mask(c;max_bytes=0)
    @test_throws ArgumentError build(ids=[3,3])
    @test_throws ArgumentError build(ids=[3])
    @test_throws ArgumentError build(t=reverse(adc))
    @test_throws ArgumentError build(t=adc[1:6])
    @test_throws ArgumentError build(dwell=0.)
    @test_throws ArgumentError build(key=V.Group(acquisition=-1))
    @test_throws ArgumentError build(r=[a,a])
    @test_throws ArgumentError build(r=[a,V.Readout(ordinal=2,readout=2,offset=4,count=3,center=1,partition=1)])
    @test_throws ArgumentError build(x=data.*NaN32)
    @test_throws ArgumentError build(meta=V.Provenance(source=:grid,raw_units=:grid,permutation=[1,1]))
    meta=V.Provenance(source=:measured,raw_units=:cycles_per_m,transforms=(:scale,:reverse))
    xy=Float64.(reshape(1:14,2,7)./32)
    for family in (:stars,:spirals)
        s=build(s=V.Stack(family,xy),meta=meta)
        @test V.coordinates(s,1)[1:2,:]==xy[:,1:4]
        @test V.coordinates(s,2)[3,:]==zeros(3)
        @test_throws ArgumentError V.acquired_mask(s)
    end
    nodes=vcat(xy,reshape(Float64.(-3:3)./8,1,:))
    for family in (:radial,:spiral,:cones,:other)
        vol=build(s=V.Explicit(family,nodes),meta=meta)
        @test V.coordinates(vol,2)==nodes[:,5:end]
        @test V.source_rows(vol)==[1,2]
    end
    for bad in (xy,nodes[:,1:6],nodes.*NaN,vcat(xy,zeros(1,7)))
        @test_throws ArgumentError build(s=V.Explicit(:other,bad),meta=meta)
    end
    @test_throws ArgumentError build(s=V.Stack(:stars,nodes),meta=meta)
    @test_throws ArgumentError build(s=V.Explicit(:radial,nodes))
    @test V.adc_indices(a)==1:4
    @test V.adc_indices(b)==2:-1:0
    equal=[a,V.Readout(ordinal=1,readout=2,partition=1,offset=5,count=4,center=2)]
    cube=reshape(ComplexF64.(1:16),4,2,2)
    coords=reshape(Float32.(1:24)./64,3,4,2)
    dense=V.dense_block(group,g,[20,3],equal,cube,:other,coords,meta)
    @test Base.mightalias(dense.signal,cube)
    @test Base.mightalias(V.coordinates(dense,1),coords)
    @test V.signalview(dense,2)==cube[:,2,:]
    @test eltype(dense.signal)==ComplexF64
    @test_throws ArgumentError V.dense_block(group,g,[20,3],equal,cube,:other,permutedims(coords,(1,3,2)),meta)
    @test_throws ArgumentError V.dense_block(group,g,[20,3],rows,cube,:other,coords,meta)
    @test_throws ArgumentError build(meta=V.Provenance(source=:grid,raw_units=:grid,transforms=(:unknown,)))
    @test V.memory((256,256,256),15).volume==128*1024^2
    @test V.memory((256,256,256),21;precision=Float64).stack==21*256*1024^2
    @test_throws OverflowError V.memory((typemax(Int),10,5),15)
    @test_throws ArgumentError V.memory(g.grid,0)
end
