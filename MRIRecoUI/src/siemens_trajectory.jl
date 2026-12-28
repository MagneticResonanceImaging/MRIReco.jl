# Mode 2 times in the VD/VE header are in microseconds. Integrate at ADC
# midpoints, using a verified rate in cycles/m/s and origin in cycles/m.
function trapezoid(fields, ns, dwell, rate, origin)
    field(k) = get(()->throw(Rejected(:timing)),fields,k)
    field("alRegridMode")==2 && field("alRegridDestSamples")==ns || throw(Rejected(:timing))
    duration,delay,up,flat,down = map(field,("aflRegridADCDuration","alRegridDelaySamplesTime",
        "alRegridRampupTime","alRegridFlattopTime","alRegridRampdownTime"))
    all(isfinite,(duration,delay,up,flat,down)) && min(delay,up,flat,down)>=0 &&
        rate>0 && isapprox(duration,ns*dwell;rtol=1e-6) &&
        delay+duration<=up+flat+down+1e-7 || throw(Rejected(:timing))
    map(1:ns) do i
        t = delay+(i-0.5)*dwell
        a,b,c = min(t,up),clamp(t-up,0,flat),clamp(t-up-flat,0,down)
        area = (up==0 ? 0 : a^2/(2up))+b+c-(down==0 ? 0 : c^2/(2down))
        origin+rate*area*1e-6
    end
end

function csvrow(io,n)
    eof(io) && throw(Rejected(:nodecount))
    line = readline(io)
    sizeof(line)<=512 && isvalid(line) || throw(Rejected(:coordinates))
    row = split(line,',')
    length(row)==n || throw(Rejected(:coordinates))
    row
end

function scalar(s)
    x = tryparse(Float64,s)
    !isnothing(x) && isfinite(x) || throw(Rejected(:coordinates))
    x
end

function read_trajectory(io,d,fields)
    d.conversion.block=="trajectory" || throw(Rejected(:blocked))
    !d.grouped && !d.unsupported && d.reversed==0 || throw(Rejected(:series))
    ns,np = d.samples,d.profiles
    2<=ns && np<=65536 && ns*np<=4_000_000 && d.signal<=1024^3 || throw(Rejected(:capacity))
    readline(io)=="source,units,nx,ny,fx_mm,fy_mm,fz_mm,dwell_us,rate,origin" || throw(Rejected(:coordinates))
    row = csvrow(io,10)
    source,units = row[1:2]
    source in ("nominal","measured","explicit","trapezoid") || throw(Rejected(:coordinates))
    units in ("cycles/m","cycles/pixel") || throw(Rejected(:scale))
    nx,ny,fx,fy,fz,dt,rate,origin = scalar.(row[3:end])
    all(n->isinteger(n) && 1<=n<=65535,(nx,ny)) &&
        all(f->0<f<=1e6,(fx,fy,fz)) || throw(Rejected(:scale))
    0<dt<=1e6 && isapprox(dt,d.dwell;rtol=1e-6) || throw(Rejected(:timing))
    scale = units=="cycles/m" ? (fx/(1000nx),fy/(1000ny)) : (1.0,1.0)
    nodes = Array{Float32}(undef,2,ns,np)
    if source=="trapezoid"
        units=="cycles/m" || throw(Rejected(:scale))
        radii = trapezoid(fields,ns,dt,rate,origin)
        readline(io)=="profile,angle_rad" || throw(Rejected(:angles))
        for p in 1:np
            index,angle = csvrow(io,2)
            tryparse(Int,index)==p || throw(Rejected(:ordering))
            theta = scalar(angle)
            abs(theta)<=2pi || throw(Rejected(:angles))
            for i in 1:ns
                nodes[1,i,p] = cos(theta)*radii[i]*scale[1]
                nodes[2,i,p] = sin(theta)*radii[i]*scale[2]
            end
        end
    else
        rate==origin==0 && readline(io)=="profile,sample,kx,ky" || throw(Rejected(:ordering))
        for p in 1:np, i in 1:ns
            a,b,x,y = csvrow(io,4)
            tryparse(Int,a)==p && tryparse(Int,b)==i || throw(Rejected(:ordering))
            nodes[1,i,p] = scalar(x)*scale[1]
            nodes[2,i,p] = scalar(y)*scale[2]
        end
    end
    eof(io) || throw(Rejected(:nodecount))
    report = sampling_report(nodes,dt,String(source);radial=source in ("nominal","trapezoid"))
    plan = (; d.conversion...,block=nothing,grid=(Int(nx),Int(ny),1),fov=(fx,fy,fz),
              inferred=String[],missing_fields=String[])
    checked = radial_report(report,plan.grid,d.channels)
    warnings = ["Using acquisition dwell without an ADC vector."]
    source=="nominal" && push!(warnings,"Nominal coordinates do not measure gradient delays.")
    provenance = (;format=".csv",mapping=source=="trapezoid" ? "profile angles" : "kx, ky",
        shape=source=="trapezoid" ? (np,) : (np*ns,2),layout="indexed",order="xy",polarity="++",
        selection=Int[],factors=scale,excludedSamples=0,warnings,outputUnits="cycles/pixel",
        timingSource="acquisition dwell",timing=false,units=String(units),grid=plan.grid[1:2],fov=plan.fov)
    (; nodes,detail=(; d...,conversion=plan,trajectory=(; checked...,units=String(units),provenance)))
end

using ..MRIRecoUI: checked_stamp, stamp
function bound_trajectory(io,path,d,signature)
    if signature isa AbstractDict
        companion = signature["path"]
        expected = signature["stamp"]
        xyz=length(signature["options"])==12
        d.conversion.block=="trajectory" && !d.grouped && (xyz ? d.volume.external : !d.unsupported && !d.volume.candidate) && d.reversed==0 ||
            throw(Rejected(:series))
        2<=d.samples && d.profiles<=65536 && d.samples*d.profiles<=4_000_000 &&
            d.signal<=1024^3 || throw(Rejected(:capacity))
        function verify_external(st)
            !isnothing(st) && 0<st.size<=TRAJ_LIMIT && string(st)==expected || throw(Rejected(:changed))
        end
        verify_external(checked_stamp(dirname(companion),companion))
        bytes = open(companion,"r") do f
            verify_external(stamp(stat(f)))
            b = read(f,TRAJ_LIMIT+1)
            verify_external(stamp(stat(f)))
            b
        end
        result = try
            bytes,ext = parentmodule(@__MODULE__).InputProbe.numeric(bytes)
            if xyz
                bind_volume(bytes,ext,d,signature["options"])
            elseif ext==".csv" && startswith(String(bytes[1:min(end,20)]),"source,units,")
                meta = siemens_header(io,raid_entries(seekstart(io))[d.number])
                read_trajectory(IOBuffer(bytes),d,meta.fields)
            else
                import_nodes(bytes,ext,d,signature["options"])
            end
        catch err
            err isa Rejected && rethrow()
            throw(Rejected(:arrayformat))
        end
        verify_external(checked_stamp(dirname(companion),companion))
        return result
    end
    companion = path * ".$(d.number).trajectory.csv"
    verify(st) = string(st)==signature || throw(Rejected(:changed))
    verify(checked_stamp(dirname(path),companion))
    meta = siemens_header(io,raid_entries(seekstart(io))[d.number])
    open(companion,"r") do f
        verify(stamp(stat(f)))
        binding = read_trajectory(f,d,meta.fields)
        verify(stamp(stat(f)))
        binding
    end
end
