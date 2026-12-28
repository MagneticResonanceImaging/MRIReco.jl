MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI), "src", "phantom.jl"))
using MRIRecoUI.Phantom: reconstruct, pixels

@testset "MRIRecoUI M03" begin
    @testset "Complex direct reconstruction and orientation" begin
        stages = String[]
        (; source, k, plane) = reconstruct(event -> push!(stages, event))
        @test stages == ["phantom","sampling","direct"]
        @test size(plane) == size(k) == size(source) == (128,128)
        @test eltype(plane) <: Complex
        @test all(isfinite,plane)
        # Independent centered inverse DFT in Float64, without FFTW or MRIReco.
        n = size(k,1)
        coords = -n÷2:n÷2-1
        inverse = [cispi(2*x*u/n)/n for x in coords, u in coords]
        reference = inverse * ComplexF64.(k) * transpose(inverse)
        err = maximum(abs,plane-reference)
        relative = sqrt(sum(abs2,plane-reference)/sum(abs2,reference))
        @info "Complex errors" inverse_dft=err phantom=maximum(abs,plane-source) relative
        @test relative < 1e-5
        @test err < 2e-6
        @test maximum(abs,plane-source) < 2e-6
        @test maximum(abs,imag.(plane)) > 0.1
        bytes = hex2bytes(pixels(plane))
        @test length(bytes) == 128^2
        for (x,y,value) in ((21,16,255),(79,87,240),(0,0,0),(49,50,33))
            @test bytes[1+x+n*y] == value
        end
    end
    @testset "Ownership, stale results and dismissal" begin
        s = serve(open_browser=false)
        try
            key = String(pair(s,pairing_url(s)).body)
            connect_session(s,key) do ws
                @test readstate(ws)["demo"]["state"] == "idle"
                connect_session(s,key) do viewer
                    @test !readstate(viewer)["control"]
                    @test action(viewer,"demo:0")["demo"]["id"] == 0
                    @test action(ws,"demo:0")["demo"]["state"] == "running"
                    @test action(ws,"demo:0")["demo"]["id"] == 1
                    @test action(ws,"demo:1")["demo"]["id"] == 1
                    @test action(ws,"guide:0:next")["version"] == 0
                    @test action(viewer,"dismiss:1")["demo"]["state"] == "running"
                    @test action(ws,"dismiss:0")["demo"]["state"] == "running"
                    @test action(ws,"dismiss:1")["demo"]["state"] == "idle"
                    @test !MRIRecoUI.publish!(s,1,:ready,"stale")
                    @test isnothing(action(ws,"status")["demo"]["pixels"])
                    @test action(ws,"demo:0")["demo"]["id"] == 2
                    @test action(ws,"status")["revision"] == 0
                end
            end
        finally
            close(s)
        end
    end
end
