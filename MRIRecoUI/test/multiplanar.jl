using Test, MRIRecoUI

@testset "V01 linked orthogonal planes" begin
    M=MRIRecoUI.Multiplanar
    idle=(;state=:idle)
    src=M.source(idle,0)
    frame=M.render(src,M.MARKER,0,1,false)
    @test frame.grid==(112,88,64)
    @test frame.voxel==(1.5,1.75,2.)
    @test frame.mm==(-36.,-26.25,24.)
    @test frame.intensity==1
    decode(p)=reshape(ntoh.(reinterpret(UInt16,hex2bytes(p.pixels))),p.width,p.height)
    for (plane,axes) in zip(frame.planes,M.PLANES)
        a=decode(plane)
        @test size(a)==(frame.grid[axes[1]],frame.grid[axes[2]])
        @test argmax(a)==CartesianIndex(M.MARKER[axes[1]],M.MARKER[axes[2]])
        @test maximum(a)==65535
    end
    @test isnothing(M.render(src,(0,1,1),0,1,false))
    @test isnothing(M.render(src,(1,1,65),0,1,false))
    @test isnothing(M.render(src,M.MARKER,0,1,true))
    @test isnothing(M.render(src,M.MARKER,3,1,false))
    @test isnothing(M.render(src,M.MARKER,1,0,false))
    @test M.render(src,M.MARKER,0,2,false).intensity<1
    @test isnothing(M.render(src,(1,1,1),1,2,true).intensity)
    @test sum(abs2(M.phantom(M.MARKER...,c,1)) for c in 1:2)≈1
    data=zeros(ComplexF32,6,4,3*3)
    data[2,3,2]=5
    data[2,3,5]=3im
    data[2,3,8]=4
    d=(;state=:ready,id=9,file=(;dims=(6,4),depth=3,channels=2,fov=[60.,32.,9.]),
       result=(;volume=data,peak=5f0))
    s=(;demo=d,lock=ReentrantLock())
    @test isnothing(M.source(d,0))
    @test isnothing(M.source(d,8))
    @test isnothing(M.request(s,"mpr:2:9:1:1:0:1:2:bad"))
    @test isnothing(M.request(s,"mpr:2:9:1:1:0:1:2"))
    @test isnothing(M.request(s,"mpr:2:8:1:1:0:1:2:2").view)
    result=M.request(s,"mpr:3:9:0:1:0:2:3:2")
    @test result.seq==3 && result.run==9
    @test result.view.mm==(10.,16.,3.)
    @test result.view.intensity==5
    @test M.request(s,"mpr:4:9:1:1:1:2:3:2").view.intensity≈pi/2
    @test M.request(s,"mpr:5:9:2:1:0:2:3:2").view.intensity==4
    series=cat(data[:,:,1:3],data[:,:,1:3].*0.5f0;dims=4)
    advanced=(;s...,sense=(;result=(;image=series,peak=5f0,maps=zeros(ComplexF32,6,4,3,2))))
    @test M.request(advanced,"mpr:6:9:-1:2:0:2:3:2").view.intensity==2.5
    @test M.request(advanced,"mpr:7:9:-1:1:0:2:3:2").view.intensity==5
    @test isnothing(M.request(advanced,"mpr:8:9:-1:3:0:2:3:2").view)
    one=(;d...,file=(;d.file...,channels=1),result=(;volume=data[:,:,1:3],peak=5f0))
    @test M.render(M.source(one,9),(2,3,2),1,1,false).intensity==5
    @test isnothing(M.render(M.source(one,9),(2,3,2),0,1,false))
end
