# Numerical code is loaded only by the reconstruction worker.
module RadialVolume
using ..MRIRecoUI: MRDReader, Radial3D, Spiral3D, Phantom, VolumeAdjoint
const M=Phantom.MRIReco

function reconstruct(b,stage=identity;gpu=Phantom.accelerator[],simulate=false,trace=identity,spiral=false,noise=0,seed=1,prepare=false)
    stage("coordinates")
    a=spiral ? Spiral3D.review(b) : Radial3D.analyze(b)
    !isnothing(a) && isnothing(a.block) || error("Unsupported volume acquisition")
    grid=b.geometry.grid
    nc=length(b.channels)
    stage("density")
    xyz=spiral ? Spiral3D.nodes(b) : b.sampling.xyz
    tr=M.Trajectory(xyz,length(b.rows),a.ns;circular=false)
    acq=Phantom.RecoContract.acquisition(tr,reshape([b.signal],1,1,1),grid;fov=b.geometry.fov_mm)
    C=Phantom.RecoContract
    request=C.request(acq,gpu;method=spiral ? :spiral3d : :radial3d,channels=b.channels)
    C.execute(request,gpu) do prepared
        source = simulate ? c -> [Radial3D.object(i,j,k,c,nc) for i in 1:grid[1],
            j in 1:grid[2],k in 1:grid[3]] : nothing
        if prepare
            simulate && VolumeAdjoint.simulate!(b.signal,prepared,source,gpu,noise,seed)
            return (;acq=prepared,weights=spiral ? nothing : a.weights,mask=nothing,fov=b.geometry.fov_mm)
        end
        weights,convention=if !spiral
            a.weights,:full
        elseif isnothing(gpu)
            only(M.samplingDensity(prepared,grid)),:sqrt
        else
            gpu.CUDA.free_memory()>a.bytes || error("Insufficient device memory")
            gpu.density(tr,grid),:device_full
        end
        VolumeAdjoint.reconstruct(prepared,weights;convention,gpu,stage,source,trace,noise,seed)
    end
end

function run(args,bytes,stage;prepare=false)
    if args[1]=="g3s"
        b=Spiral3D.lesson(Symbol(args[2]),parse(Int,args[3]),parse(Int,args[4]))
        return reconstruct(b,stage;prepare,simulate=true,spiral=true,noise=parse(Int,args[5]),seed=parse(Int,args[6]))
    end
    if args[1]=="g3r"
        b=Radial3D.lesson(Symbol(args[2]),parse(Int,args[3]),parse(Int,args[4]))
        return reconstruct(b,stage;prepare,simulate=true)
    end
    spiral=args[1]=="spiral3d"
    group=parse(Int,args[2])
    unit=args[3]
    family=spiral ? Symbol(args[4]) : :other
    MRDReader.inspect(bytes;unit,family,consume=(rows,m,plans)->begin
        report=m.volume.reports[group]
        valid=spiral ? report.spiral : report.radial
        isnothing(valid.block) || error("Unsupported group")
        b=MRDReader.volume_block(rows,m,plans[group];unit=m.volume.unit,family=m.volume.family)
        reconstruct(b,stage;prepare,spiral)
    end)
end
end
