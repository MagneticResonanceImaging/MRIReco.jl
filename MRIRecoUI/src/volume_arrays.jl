# External coordinates use the same ADC order as the confirmed signal.
function volume_nodes(R,bytes,ext,ns,np,grid,fov,dt,settings,components)
    unit,layout,mapping,key=settings
    nd=components
    spec=nd==3 ? r"^[xyz]{3}[+-]{3}$" : r"^[xy]{2}[+-]{2}$"
    R.validtraj(occursin(spec,mapping) && allunique(mapping[1:nd]),:axes)
    if ext==".csv"
        io=IOBuffer(bytes)
        names=strip.(split(lowercase(strip(readline(io))),','))
        cols=["kx","ky","kz"][1:nd]
        R.validtraj(sort(names)==sort([cols;"sample";"profile"]),:axes)
        k=indexin([cols;"sample";"profile"],names)
        nodes=Array{Float32}(undef,nd,ns,np)
        for p in 1:np,s in 1:ns
            row=R.csvrow(io,nd+2)
            R.validtraj(tryparse(Int,row[k[end-1]])==s && tryparse(Int,row[k[end]])==p,:ordering)
            for i in 1:nd
                nodes[i,s,p]=R.scalar(row[k[i]])
            end
        end
        R.validtraj(eof(io),:nodecount)
    else
        fields=isempty(key) ? String[] : String.(split(key,','))
        arrays,t,_=R.numeric_members(bytes,ext,fields)
        R.validtraj(length(arrays)==1,:keys)
        a=only(arrays)
        labels=Dict('d'=>nd,'s'=>ns,'p'=>np)
        choices=filter(o->size(a)==Tuple(labels[c] for c in o),AxisInference.PACKED)
        layout=="auto" && length(choices)==1 && (layout=only(choices))
        R.validtraj(layout in choices,:axes)
        nodes=permutedims(Float32.(a),Tuple(AxisInference.permutation(layout,"dsp").forward))
        if !isnothing(t)
            R.validtraj(length(t)==ns*np && all(isfinite,t) && count(!=(1),size(t))==1,:timing)
            for i in 2:length(t)
                gap=(Float64(t[i])-t[i-1])*1e6
                R.validtraj(gap>0 && (mod(i-1,ns)==0 || isapprox(gap,dt;rtol=1e-5,atol=1e-5)),:timing)
            end
        end
    end
    axes=AxisInference.permutation(mapping[1:nd],"xyz"[1:nd]).forward
    ordered=nodes[axes,:,:]
    for i in 1:nd
        mapping[nd+i]=='-' && (selectdim(ordered,1,i).*= -1)
    end
    MRDReader.scale_volume!(ordered,grid,fov,unit)
end
