using Test, MRIRecoUI
@testset "MRIRecoUI M11" begin
    U = MRIRecoUI
    s = U.serve(open_browser=false,check_cuda=false)
    try
        s.controller = :owner
        req(msg,who=:owner) = U.comparison_request(s,who,msg)
        v = reshape(ComplexF32.(1:320),8,8,5)
        d = s.demo
        d.result = U.ViewerResult(v,320f0,"test","")
        d.state = :ready
        d.id = 4
        @test isempty(first(req("pin:0:4:1:magnitude:0",:guest)).items)
        for msg in ("pin:0:3:1:magnitude:0","pin:0:4:0:magnitude:0","pin:1:4:1:magnitude:0","pin:0:4:1:invalid:0")
            @test isempty(first(req(msg)).items)
        end
        @test first(req("pin:0:4:1:magnitude:0")).bytes==sizeof(v)
        @test first(req("pin:1:4:2:magnitude:0")).bytes==sizeof(v)
        @test isnothing(last(req("tiles:1:1:1:1:2")))
        @test isnothing(last(req("tiles:2:0:1:1:2")))
        @test U.comparison_tiles(last(req("tiles:2:1:2:1:2"))).reason=="Select the same slice"
        q = last(req("tiles:2:1:1:1:2"))
        t = U.comparison_tiles(q)
        @test t.peak==0 && all(==('0'),t.pixels)
        a = first(q.pins)
        for change in ((grid=(8,8,1),),(orientation="flipped",),(mode="phase",),(crop=true,),(units="other",),(group=(2,),))
            @test !isnothing(U.mismatch(a,(;a...,meta=merge(a.meta,change))))
        end
        @test !isnothing(U.mismatch(a,(;a...,source=:other)))
        @test first(req("pin:2:4:1:magnitude:1")).revision==3
        @test !isnothing(first(req("pin:3:4:1:magnitude:1")).error)
        @test U.comparison_tiles(last(req("tiles:3:1:1:1:3"))).reason=="Different crops"
        U.invalidate!(d)
        @test length(first(req("remove:3:2")).items)==2
        @test length(first(req("remove:3:2")).items)==2
        @test isempty(first(req("unpin:4")).items)
        @test v[1]==1 && v[end]==320
        # Simulate a locally selected file and two views of a multichannel run.
        mktempdir() do dir
            path = joinpath(dir,"private.mrd")
            write(path,"source")
            entry = U.MRDEntry("local",path,U.stamp(stat(path)))
            s.mrd.selected = entry.id
            push!(s.mrd.entries,entry)
            d.state = :ready
            d.file = (;example=false,depth=1,channels=2,key=(0,0,0),centers=(4,))
            d.result = U.ViewerResult(v,320f0,"test","")
            @test isnothing(U.capture_pin(s,1,"phase",false))
            p = U.capture_pin(s,2,"phase",false)
            @test !isnothing(U.mismatch(p,U.capture_pin(s,3,"phase",false)))
            @test !isnothing(U.mismatch(p,(;p...,meta=merge(p.meta,(kind="Estimated map",)))))
            rev = s.comparison.revision
            info = first(req("pin:$rev:$(d.id):2:magnitude:0"))
            @test !occursin("private",U.JSON.json(info))
            @test length(first(req("pin:$(rev+1):$(d.id):3:magnitude:0")).items)==2
            @test U.comparison_tiles(last(req("tiles:$(rev+2):1:1:1:2"))).peak==64
            first(req("remove:$(rev+2):1"))
            @test read(path,String)=="source"
            @test isempty(first(req("remove:$(rev+3):1")).items)
            @test read(path,String)=="source"
        end
        x = ComplexF32[cis(3.1) 0; 2 3]
        y = ComplexF32[cis(-3.1) 2; 3 5]
        @test U.delta(x,y,5f0,5f0,true)[1,1] ≈ 2pi-6.2 atol=1e-6
        @test U.delta(x,y,5f0,5f0,true)[1,2]==0
        @test U.delta(x,y,5f0,5f0,false)==Float32[0 2; 1 2]
        if get(ENV,"MRIUI_TEST_GPU","")=="1"
            b = s.comparison
            b.device = U.start_comparison_device()
            for phase in (true,false)
                p = (;a...,meta=merge(a.meta,(mode=phase ? "phase" : "magnitude",)))
                data,device = U.difference((;b.device,b.io,cuda=true),p,p,x,y)
                @test device=="CUDA GPU"
                @test data≈U.delta(x,y,a.meta.peak,a.meta.peak,phase) atol=1f-6
            end
        end
    finally
        close(s)
    end
end
