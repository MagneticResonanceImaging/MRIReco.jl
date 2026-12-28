# Bounded ParaVision 6 Cartesian subset following MRIFiles.RawAcquisitionDataFid.
# Read only numeric encoding fields. Never send raw JCAMP records to a browser.
function bruker_grid(root)
    function header(name)
        path=joinpath(root,name)
        sig=checked_stamp(root,path)
        !isnothing(sig) && 0<sig.size<=2^20 || error("Missing Bruker parameters")
        text=String(read_source(root,MRDEntry("",path,sig)))
        isvalid(text) || error("Invalid JCAMP")
        fields=Dict{String,String}()
        for block in split(replace(text,"\r"=>""),r"(?m)^##")
            startswith(block,"\$") || continue
            parts=split(block[2:end],'=';limit=2)
            length(parts)==2 || error("Incomplete JCAMP record")
            key=strip(parts[1])
            haskey(fields,key) && error("Repeated JCAMP parameter")
            fields[key]=strip(first(split(parts[2],"\$\$";limit=2)))
        end
        fields,sig
    end
    a,acqp=header("acqp")
    m,method=header("method")
    a["GO_raw_data_format"]=="GO_32BIT_SGN_INT" && a["BYTORDA"]=="little" &&
        a["GO_block_size"]=="Standard_KBlock_Format" && a["ACQ_dim"]=="2" &&
        all(k->a[k]=="1",("NSLICES","NR","ACQ_n_echo_images","ACQ_phase_factor","NI")) &&
        m["PVM_SpatDimEnum"]=="<2D>" && m["Method"] in ("<Bruker:FLASH>","<FLASH>") ||
        error("Expected one Cartesian FLASH acquisition")
    function numbers(s,n)
        b=match(r"^\(\s*(\d+)\s*\)\s+([+\-\d\s]+)$",s)
        !isnothing(b) && parse(Int,b[1])==n || error("Invalid JCAMP shape")
        v=parse.(Int,split(b[2]))
        length(v)==n || error("Missing encoding step")
        v
    end
    width,ny=numbers(a["ACQ_size"],2)
    nx=width÷2
    nc=parse(Int,m["PVM_EncNReceivers"])
    iseven(width) && 8<=nx<=1024 && 8<=ny<=1024 && 1<=nc<=64 &&
        nx*ny<=1_000_000 && nx*ny*nc<=8_000_000 &&
        numbers(m["PVM_EncMatrix"],2)==[nx,ny] || error("Unsupported grid")
    ky=numbers(m["PVM_EncSteps1"],ny)
    sort(ky)==collect(-(ny÷2):(ny-1)÷2) || error("Incomplete encoding")
    stride=cld(8nx*nc,1024)*1024
    path=joinpath(root,"fid")
    sig=checked_stamp(root,path)
    sig.size==stride*ny || error("Invalid fid length")
    (;path,sig,acqp,method,nx,ny,nc,stride,lines=ky .+ (ny÷2+1))
end

function bruker_signal(g)
    bytes=read_source(dirname(g.path),MRDEntry("",g.path,g.sig))
    raw=reshape(reinterpret(Complex{Int32},bytes),g.stride÷8,g.ny)
    data=Array{ComplexF32}(undef,g.nx,g.ny,g.nc)
    for (j,line) in enumerate(g.lines)
        data[:,line,:]=reshape(@view(raw[1:g.nx*g.nc,j]),g.nx,g.nc)
    end
    data
end
