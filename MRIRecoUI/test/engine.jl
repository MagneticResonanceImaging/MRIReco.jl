@testset "R00 engine identity" begin
    U = MRIRecoUI
    e = U.engine_identity()
    @test e == U.identify_engine()
    @test length(e.digest) == length(e.signature) == 64
    @test all(in(U.ENGINE_PRESETS), e.presets)
    @test U.engine_status().source == first(e.digest, 12)
    @test !occursin(pkgdir(U.MRIReco), string(U.engine_status()))
    @test_throws ErrorException U.verify_engine(repeat("0",64))
    @test_throws ErrorException U.verify_engine(e.signature, "../direct.toml")
    @test_throws ErrorException U.verify_engine(e.signature, "direct";
        actual=merge(e, (;api=false, presets=())))
    mktempdir() do root
        write(joinpath(root, "Project.toml"), "version = \"0.9.2\"")
        mkpath(joinpath(root, "reco_plans"))
        file = joinpath(root, "reco_plans", "direct.toml")
        write(file, "first")
        a = U.engine_digest(root)
        write(file, "second")
        @test U.engine_digest(root) != a
    end
end
