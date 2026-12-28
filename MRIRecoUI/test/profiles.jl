@testset "MRIRecoUI M06" begin
    R = MRDReader
    B = R.M
    mktempdir() do dir
        path = joinpath(dir,"profiles.mrd")
        R.example(path)
        raw = MF.RawAcquisitionData(MF.ISMRMRDFile(path))
        rows = raw.profiles
        meta = (grid=[32,32,1],kind="cartesian")
        plan() = R.profile_plans(rows,meta)
        reason() = only(plan().report.options).problem
        reverse!(rows)
        @test getproperty.(only(plan().plans),:index) == collect(32:-1:1)
        reverse!(rows)
        rows[1].head.flags = B.ACQ_IS_NOISE_MEASUREMENT
        rows[2].head.flags = B.ACQ_IS_PARALLEL_CALIBRATION
        rows[3].head.flags = B.ACQ_IS_NAVIGATION_DATA
        rows[4].head.flags = B.ACQ_IS_PARALLEL_CALIBRATION_AND_IMAGING
        rows[5].head.flags = B.ACQ_IS_REVERSE
        rows[5].head.center_sample = 15
        rows[5].head.discard_pre = 2
        rows[5].head.discard_post = 3
        lastrow = rows[end].head.idx
        lastrow.slice,lastrow.contrast,lastrow.repetition = 2,3,4
        p = plan()
        @test p.report.counts == (noise=1,reference=1,auxiliary=1,image=29)
        @test (p.noise,p.reference,p.auxiliary) == ([1],[2],[3])
        @test p.report.options[2].key == (2,3,4)
        @test p.report.options[1].preview.combined == 1
        @test !p.report.options[1].preview.complete
        @test getproperty.(p.plans[1],:index) == collect(4:31)
        line = p.plans[1][2]
        @test (line.x,line.y,line.z,line.offset,line.width) == (3,4,0,13,27)
        @test rows[line.index].data[range(line.start,step=line.step,length=line.width),:] ==
              rows[5].data[29:-1:3,:]
        MF.save(MF.ISMRMRDFile(path),raw)
        bytes = read(path)
        @test R.inspect(bytes).preparation == p.report
        @test read(path) == bytes
        lastrow.slice,lastrow.contrast,lastrow.repetition = 0,0,0
        h = rows[end].head
        h.idx.average = 1
        @test reason() == :mixed
        h.idx.average = 0
        h.idx.kspace_encode_step_1 = 30
        @test reason() == :duplicate
        h.idx.kspace_encode_step_1 = 32
        @test reason() == :bounds
        h.idx.kspace_encode_step_1 = 31
        h.discard_pre = 32
        @test reason() == :discard
        h.discard_pre = 17
        @test reason() == :center
        h.discard_pre = 0
        h.active_channels = 2
        @test reason() == :mixed
        h.active_channels = 1
        h.trajectory_dimensions = 2
        @test reason() == :mixed
        foreach(r->r.head.trajectory_dimensions=2,rows)
        @test reason() == :nodes
        radial = R.profile_plans(rows,(grid=meta.grid,kind="radial"))
        @test isnothing(first(only(radial.plans)).x)
        @test !only(radial.report.options).preview.complete
        foreach(r->r.head.flags=B.ACQ_IS_NOISE_MEASUREMENT,rows)
        @test plan().report.problem == :empty
        @test isempty(plan().plans)

        s = serve(input_root=dir,open_browser=false)
        try
            m = s.mrd
            cmd(x) = MRIRecoUI.mrd_command!(s,"mrd:$(m.revision):$x")
            cmd("refresh")
            m.selected = only(m.entries).id
            m.plans = Any[p.plans...,nothing]
            m.state = :ready
            cmd("prepare-3")
            @test m.prepared == 0
            cmd("prepare-2")
            @test m.prepared == 2
            @test !hasproperty(MRIRecoUI.mrd_snapshot(m),:plans)
            MRIRecoUI.mrd_command!(s,"mrd:1:undo")
            @test m.prepared == 2
            cmd("undo")
            @test m.prepared == 0 && m.state == :ready
            @test read(path) == bytes
            write(path,"changed")
            cmd("prepare-1")
            @test m.error == "changed" && isempty(m.plans)
        finally
            close(s)
        end
    end
end
