# Run from the checkout root with julia --project=. MRIRecoUI/examples/quick_ute.jl
# Make an isolated teaching acquisition. No scanner files or downloads are used.
using FFTW, ZipArchives
import MRIReco
const Backend=MRIReco._ui_module()
isdefined(Backend,:MRDReader) || Backend.include(joinpath(@__DIR__,"..","src","mrd_reader.jl"))
include(joinpath(@__DIR__, "..", "test", "siemens_fixture.jl"))

function make_ute_example(parent)
    out=mktempdir(parent;prefix="MRIRecoUI-example-",cleanup=false)
    dat=joinpath(out,"teaching.dat")
    n=128
    ns,np=500,1572
    function protocol(h)
        replace(h,"Resolution = 2"=>"Resolution = 128","Lines = 2"=>"Lines = 128",
            "Partitions = 2"=>"Partitions = 1","FOV = 40"=>"FOV = 140",
            "FOV = 20"=>"FOV = 140"," = 2000"=>" = 1700")
    end
    synthetic_raid(dat;adc=ns,profiles=np,planar=true,pulseq=true,edit_header=protocol)
    # Analytic geometry with asymmetric landmarks, two smooth receive fields.
    function object(x,y)
        disk(a,b,r)=hypot(x-a,y-b)<r
        hypot(x,y)>0.88 && return 0.0
        hypot(x,y)>0.81 && return 0.85
        disk(-0.27,-0.27,0.27) && return 0.98
        disk(0.31,-0.28,0.17) && return 0.56
        disk(0.32,0.28,0.23) && return 0.07
        disk(-0.22,0.38,0.12) && return 0.7
        return 0.28
    end
    angles=2pi.*(0:np-1)./np
    radius=0.48 .* (0:ns-1)./(ns-1)
    kx=radius*cos.(angles)'
    ky=radius*sin.(angles)'
    # Oversample before bilinear interpolation at center-out ADC locations.
    function signal(coil)
        a=zeros(ComplexF32,4n,4n)
        for j in -64:63, i in -64:63
            x,y=i/64,j/64
            a[2n+i+1,2n+j+1]=object(x,y)*(1+coil*0.48x)*cis(coil*0.3y)
        end
        k=fftshift(fft(ifftshift(a)))
        function lookup(x,y)
            u,v=4n*x+2n+1,4n*y+2n+1
            i,j=floor(Int,u),floor(Int,v)
            s,t=u-i,v-j
            ComplexF32((1-t)*((1-s)*k[i,j]+s*k[i+1,j])+t*((1-s)*k[i,j+1]+s*k[i+1,j+1]))
        end
        lookup.(kx,ky)
    end
    echoes=(signal(-1),signal(1))
    # Replace only the payload of the two-channel RAID fixture just created.
    open(dat,"r+") do io
        seek(io,10240)
        header_bytes=Int(read(io,UInt32))
        seek(io,10240+header_bytes+3*192)
        for p in 1:np
            skip(io,192)
            for samples in echoes
                skip(io,32)
                write(io,copy(samples[:,p]))
            end
        end
        @assert position(io)+192==filesize(dat)
    end
    ZipWriter(joinpath(out,"ktraj_data.npz")) do z
        for (name,k) in (("ktraj_adc_x",kx),("ktraj_adc_y",ky))
            coords=Float32.(vec(k).*(n/0.14))
            header="{'descr': '<f4', 'fortran_order': True, 'shape': $(size(coords)), }"
            header*=" "^mod(-11-length(header),64)*"\n"
            io=IOBuffer()
            write(io,0x93,"NUMPY",0x01,0x00,htol(UInt16(length(header))),header,coords)
            zip_writefile(z,name*".npy",take!(io))
        end
    end
    # Reuse the built-in Cartesian teaching scan for the second walkthrough.
    Backend.MRDReader.example(joinpath(out,"teaching.mrd"))
    println("Open this synthetic acquisition with Select file")
    println(dat)
    out
end

make_ute_example(isempty(ARGS) ? homedir() : only(ARGS))
