# Generate a local MRD and a permuted NumPy equivalent from the same synthetic point source.
using MRIRecoUI
for (sym,file) in ((:MRDReader,"mrd_reader"),(:SiemensReader,"siemens_reader"),
                   (:ArrayReader,"array_reader"),(:OutputWriter,"output_writer"))
    isdefined(MRIRecoUI,sym) || MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src",file*".jl"))
end

function radial_example(dir;nc=2,mode=:full)
    grid=(16,12,8)
    ns,nr=16,32
    xyz=zeros(Float32,3,ns,nr)
    signal=zeros(ComplexF32,ns,nr,nc)
    for j in 1:nr
        z=1-(2j-1)/nr
        phi=pi*(3-sqrt(5))*j
        direction=(sqrt(1-z*z)*cos(phi),sqrt(1-z*z)*sin(phi),z)
        for i in 1:ns
            r=mode==:out ? 0.45*(i-1)/(ns-1) : 0.45*(i-9)/8
            xyz[:,i,j].=r.*direction
            x,y,w=xyz[:,i,j]
            for c in 1:nc
                signal[i,j,c]=cispi(-2*(2x-y+w))*cis(0.4c)/sqrt(nc)
            end
        end
    end
    input=joinpath(dir,"signal.npy")
    coordinates=joinpath(dir,"coordinates.npy")
    out=joinpath(dir,"radial.mrd")
    any(ispath,(input,coordinates,out)) && error("Choose an empty output directory")
    MRIRecoUI.OutputWriter.npy(input,permutedims(signal,(3,2,1)))
    MRIRecoUI.OutputWriter.npy(coordinates,permutedims(xyz,(2,3,1)))
    stamp(p)=string(MRIRecoUI.stamp(stat(p)))
    request=Dict("kind"=>"K-space","path"=>input,"stamp"=>stamp(input),"dataset"=>1,
        "depth"=>"8","out"=>out,"options"=>split("xyz cps 16 32 $nc 16 12 160 120 80 2 63860000"),
        "trajectory"=>Dict("path"=>coordinates,"stamp"=>stamp(coordinates),
                           "options"=>["cycles/pixel","spd","xyz+++",""]))
    summary=MRIRecoUI.ArrayReader.ingest(request)
    (;out,summary,signal,xyz,grid)
end

if abspath(PROGRAM_FILE)==@__FILE__
    dir=mktempdir(pwd();prefix="radial3d-",cleanup=false)
    radial_example(dir)
    println("Synthetic practice files written to ",dir)
end
