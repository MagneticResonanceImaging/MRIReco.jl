# Synthetic point source at voxel (11,6,6). No scanner files are needed.
using MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"),
                   (:ArrayReader,"array_reader"),(:OutputWriter,"output_writer"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end

function spiral_example(dir;mode=:stack,nc=2)
    mode in (:stack,:cones,:spiral) || error("Unknown trajectory")
    stack=mode==:stack
    grid=(16,12,8)
    ns,np,nz=32,4,8
    xyz=zeros(Float32,3,ns,np*nz)
    signal=zeros(ComplexF32,ns,np*nz,nc)
    for p in 0:nz-1, arm in 0:np-1, i in 1:ns
        j=p*np+arm+1
        t=(i-1)/(ns-1)
        z=stack ? 0. : (2p+1)/nz-1
        angle=2pi*(2t+arm/np+0.21z)
        kz=stack ? (p-nz÷2)/nz : 0.44z*(mode==:spiral ? t^2 : t)
        xyz[:,i,j].=(0.44t*sqrt(1-z*z)*cos(angle),0.44t*sqrt(1-z*z)*sin(angle),kz)
        x,y,w=xyz[:,i,j]
        for c in 1:nc
            signal[i,j,c]=cispi(-2*(2x-y+w))*cis(0.4c)/sqrt(nc)
        end
    end
    input=joinpath(dir,"signal.npy")
    coordinates=joinpath(dir,"coordinates.npy")
    out=joinpath(dir,"spiral.mrd")
    any(ispath,(input,coordinates,out)) && error("Choose an empty output directory")
    data=stack ? permutedims(reshape(signal,ns,np,nz,nc),(4,3,2,1)) : permutedims(signal,(3,2,1))
    nodes=stack ? xyz[1:2,:,1:np] : xyz
    MRIRecoUI.OutputWriter.npy(input,data)
    MRIRecoUI.OutputWriter.npy(coordinates,permutedims(nodes,(2,3,1)))
    stamp(p)=string(MRIRecoUI.stamp(stat(p)))
    layout=stack ? "spirals czps 32 4" : "xyz cps 32 32"
    request=Dict("kind"=>"K-space","path"=>input,"stamp"=>stamp(input),"dataset"=>1,
        "depth"=>"8","out"=>out,"options"=>split("$layout $nc 16 12 160 120 80 2 63860000"),
        "trajectory"=>Dict("path"=>coordinates,"stamp"=>stamp(coordinates),
                           "options"=>["cycles/pixel","spd",stack ? "xy++" : "xyz+++",""]))
    summary=MRIRecoUI.ArrayReader.ingest(request)
    (;out,summary,signal,xyz,grid)
end

if abspath(PROGRAM_FILE)==@__FILE__
    dir=mktempdir(pwd();prefix="spiral3d-",cleanup=false)
    for mode in (:stack,:cones,:spiral)
        spiral_example(mkdir(joinpath(dir,string(mode)));mode)
    end
    println("Synthetic practice files written to ",dir)
end
