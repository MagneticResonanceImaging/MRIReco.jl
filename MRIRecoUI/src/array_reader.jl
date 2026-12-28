module ArrayReader
using ..MRDReader
using ..MRIRecoUI: bruker_grid, bruker_signal, InputProbe, AxisInference, checked_stamp, MRDEntry, read_source
const F = MRDReader.MRIFiles
const M = MRDReader.M

include("volume_arrays.jl")

function ingest(request)
    path = request["path"]
    root = dirname(path)
    kind = request["kind"]
    opts = request["options"]
    length(opts)==12 || error("Missing acquisition settings")
    layout,order = opts[1:2]
    numeric=kind=="K-space"
    spiral=layout=="spiral"
    radial=layout!="cartesian"
    xyz=layout=="xyz"
    stack=layout in ("stars","spirals")
    volumetric=xyz || stack
    (layout in ("cartesian","radial") || (numeric && (spiral || volumetric))) || error("Unsupported sampling")
    volume=occursin('z',order)
    nz=1
    if numeric
        R=parentmodule(@__MODULE__).SiemensReader
        payload,format=InputProbe.numeric(read_source(root,MRDEntry("",path,checked_stamp(root,path))))
        a=R.signal_array(payload,format,request["dataset"])
        string(checked_stamp(root,path))==request["stamp"] || error("Changed signal")
        ndims(a)==length(order) && allunique(order) && occursin('s',order) && occursin('p',order) &&
            all(c->c in "spzc",order) || error("Unknown signal axes")
        radial && volume!=stack && error("Incompatible partition axis")
        volume && (nz=size(a,findfirst(==('z'),order)))
    else
        order in ("spc","scp","csp","cps","psc","pcs") || error("Unknown axes")
    end
    ns,np,nc,nx,ny = parse.(Int,opts[3:7])
    fx,fy,fz,dt = parse.(Float64,opts[8:11])
    frequency = parse(Int,opts[12])
    2<=ns<=65535 && (spiral ? 1 : 2)<=np<=65535 && 1<=nc<=64 && ns*np<=1_000_000 &&
        np*nz<=65536 && ns*np*nc*nz<=8_000_000 && all(x->8<=x<=1024,(nx,ny)) && nx*ny*(nc+1)<=8_000_000 ||
        error("Array exceeds limits")
    all(x->0<x<=10000,(fx,fy,fz)) && 0<dt<=1000 && 1<=frequency<=typemax(UInt32) ||
        error("Invalid physical units")
    radial || (ns,np)==(nx,ny) || error("Incomplete Cartesian grid")
    depth=xyz ? parse(Int,request["depth"]) : nz
    volumetric && !(2<=depth<=1024 && 8<=nx<=1024 && 8<=ny<=1024 && ns*np*nz<=4_000_000) &&
        error("Invalid volume geometry")
    function bytes(file,size)
        sig = checked_stamp(root,file)
        !isnothing(sig) && sig.size==size || error("File length mismatch")
        file==path && string(sig)!=request["stamp"] && error("Changed signal")
        read_source(root,MRDEntry("",file,sig))
    end
    signal = numeric || kind=="Bruker" ? nothing : bytes(path,8ns*np*nc+(kind=="DF" ? 16 : 0))
    stem = splitext(path)[1]
    nodes = zeros(Float32,0,0,0)
    if numeric
        expected=Dict('s'=>ns,'p'=>np,'z'=>nz,'c'=>nc)
        size(a)==Tuple(expected[c] for c in order) && (occursin('c',order) || nc==1) || error("Axis mismatch")
        axes=filter(c->occursin(c,order),"spzc")
        data=reshape(ComplexF32.(permutedims(a,Tuple(AxisInference.permutation(order,axes).forward))),ns,np*nz,nc)
        if radial
            tr=request["trajectory"]
            file=tr["path"]
            sig=checked_stamp(dirname(file),file)
            !isnothing(sig) && string(sig)==tr["stamp"] || error("Changed trajectory")
            b=read_source(dirname(file),MRDEntry("",file,sig))
            unit,layout_,mapping,keys=tr["options"]
            settings=["explicit",unit,layout_,mapping,string.(opts[6:10])...,keys,"confirmed"]
            d=(;samples=ns,profiles=np,channels=nc,dwell=dt,conversion=(;))
            payload,format=InputProbe.numeric(b)
            nodes=volumetric ? volume_nodes(R,payload,format,ns,np,(nx,ny,depth),(fx,fy,fz),dt,
                    tr["options"],xyz ? 3 : 2) : R.import_nodes(payload,format,d,settings;spiral).nodes
        end
    elseif kind=="DF"
        radial && nc==1 && order=="spc" || error("DF requires one 2D radial slice")
        coords = bytes(stem*".traj",16+8ns*np)
        h = reinterpret(Int32,signal[1:16])
        t = reinterpret(Int32,coords[1:16])
        Tuple(h[2:4])==(ns,np,1) && Tuple(t[2:3])==(ns,np) || error("DF header mismatch")
        data,nodes = mktempdir() do dir
            a,b = joinpath(dir,"data.df"),joinpath(dir,"data.traj")
            write(a,signal)
            write(b,coords)
            df = F.DFFile(a,b)
            ComplexF32.(F.rawdata(df)),reshape(M.kspaceNodes(M.trajectory(df)),2,ns,np)
        end
    elseif kind=="Bruker"
        g=bruker_grid(root)
        !radial && order=="spc" && path==g.path && string(g.sig)==request["stamp"] &&
            string((g.acqp,g.method))==request["headers"] && (ns,np,nc)==(g.nx,g.ny,g.nc) ||
            error("Changed or incompatible Bruker acquisition")
        data=bruker_signal(g)
    elseif kind=="CFL"
        !radial && order=="spc" || error("Only BART Cartesian ordering is verified")
        hdr = stem*".hdr"
        st = checked_stamp(root,hdr)
        !isnothing(st) && 0<st.size<=4096 || error("Missing header")
        lines = filter(x->!startswith(x,"#") && !isempty(x),strip.(readlines(IOBuffer(bytes(hdr,st.size)))))
        dims = parse.(Int,split(only(lines)))
        2<=length(dims)<=16 || error("Unsupported BART axes")
        padded = vcat(dims,ones(Int,16-length(dims)))
        padded[1:4]==[nx,ny,1,nc] && all(isone,padded[5:end]) || error("Unexpected BART dimensions")
        data = mktempdir() do dir
            base = joinpath(dir,"array")
            write(base*".hdr",join(dims," ")*"\n")
            write(base*".cfl",signal)
            reshape(ComplexF32.(F.load(F.CFLFile(base))),ns,np,nc)
        end
    elseif kind=="Array"
        shape = Dict('s'=>ns,'p'=>np,'c'=>nc)
        source = reshape(reinterpret(ComplexF32,signal),Tuple(shape[x] for x in order))
        data = permutedims(source,Tuple(findfirst(==(x),order) for x in "spc"))
        if radial
            nodes = reshape(reinterpret(Float32,bytes(stem*".nodes.f32",8ns*np)),2,ns,np)
        end
    else
        error("Unexpected input")
    end
    all(isfinite,data) && any(!iszero,data) || error("Invalid signal")
    params = M.minimalHeader((nx,ny,depth),(fx,fy,fz);numChannels=nc,f_res=frequency)
    params["reconSize"] = copy(params["encodedSize"])
    params["reconFOV"] = copy(params["encodedFOV"])
    if volumetric
        params["trajectory"]="other"
        stack && (params["enc_lim_kspace_encoding_step_2"]=M.Limit(0,nz-1,nz÷2))
        params["trajectoryDescription"]=Dict{String,Any}("identifier"=>MRDReader.VOLUME_TAGS[xyz ? 1 : layout=="stars" ? 2 : 3])
        params["enc_lim_kspace_encoding_step_1"]=M.Limit(0,np-1,0)
    elseif radial
        sampling = MRDReader.sampling_report(nodes,dt,"embedded")
        isnothing(MRDReader.radial_report(sampling,(nx,ny,1),nc;spiral).radialBlock) || error("Unsupported nodes")
        params["trajectory"] = "other"
        params["trajectoryDescription"] = Dict{String,Any}("identifier"=>(spiral ? "MRIRecoUI.spiral.out.2d" : "MRIBase.custom.2d"))
        params["enc_lim_kspace_encoding_step_1"] = M.Limit(0,np-1,0)
    end
    profiles = M.Profile[]
    for j in 1:np*nz
        h = M.AcquisitionHeader(version=1,scan_counter=j-1,number_of_samples=ns,active_channels=nc,
            available_channels=nc,center_sample=radial ? 0 : ns÷2,sample_time_us=dt,
            trajectory_dimensions=size(nodes,1),
            idx=M.EncodingCounters(kspace_encode_step_1=mod(j-1,np),kspace_encode_step_2=(j-1)÷np))
        push!(profiles,M.Profile(h,radial ? nodes[:,:,mod1(j,np)] : zeros(Float32,0,0),data[:,j,:]))
    end
    out = request["out"]
    F.save(F.ISMRMRDFile(out),M.RawAcquisitionData(params,profiles))
    result=MRDReader.inspect(read(out))
    if volumetric
        report=only(result.volume.reports)
        hasproperty(report,:block) && throw(R.Rejected(report.block))
    end
    result
end
end
