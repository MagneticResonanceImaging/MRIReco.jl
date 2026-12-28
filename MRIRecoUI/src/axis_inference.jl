"""Bounded evidence for numeric import. Axis letters refer to Julia reader order."""
module AxisInference

const LABELS=Dict("sample"=>"s","samples"=>"s","profile"=>"p","profiles"=>"p",
    "readout"=>"p","partition"=>"z","channel"=>"c","channels"=>"c",
    "coil"=>"c","component"=>"d","coordinate"=>"d")
const UNITS=Dict("cycles/m"=>"cycles/m","1/m"=>"cycles/m","cycles/pixel"=>"cycles/pixel",
    "cycles/voxel"=>"cycles/pixel","rad/m"=>"rad/m","rad/pixel"=>"rad/pixel",
    "rad/voxel"=>"rad/pixel","grid"=>"grid")

orders(s)=isempty(s) ? [""] : [string(c,r) for c in s for r in orders(replace(s,c=>""))]
const SIGNAL=Dict(2=>orders("sp"),3=>[orders("spc");orders("spz")],4=>orders("spzc"))
const PACKED=orders("dsp")
function axislabel(raw)
    text=lowercase(strip(raw))
    labels=split(text,r"[, \t]+")
    join(get(LABELS,k,k) for k in labels)
end

function mappings(dims;signal=true)
    valid(o)=all(zip(o,dims)) do (c,n)
        c=='d' ? n in (2,3) : c=='c' ? 1<=n<=64 : c=='s' ? 2<=n<=65535 : 1<=n<=65535
    end
    choices=signal ? get(SIGNAL,length(dims),String[]) :
        length(dims)==3 ? PACKED : length(dims)==2 ? SIGNAL[2] : String[]
    filter(valid,choices)
end

function describe(dims;signal=true,axes="",units="",group=nothing)
    choices=mappings(dims;signal)
    label=axislabel(axes)
    unit=get(UNITS,lowercase(strip(units)),"")
    conflict=(!isempty(axes) && !(label in choices)) || (!isempty(units) && isempty(unit))
    # Only known labels and numeric counters may cross the worker boundary.
    (;choices,axes=label in choices ? label : "",unit,conflict,
      group=group isa Integer && 0<=group<=65535 ? Int(group) : nothing)
end

function compatible_groups(signal,rows,keys)
    requested=split(keys,',';keepempty=false)
    chosen=filter(rows) do row
        isempty(requested) ? !(row["label"] in ("t","t_adc")) :
            ("#"*string(row["index"]) in requested || row["label"] in requested)
    end
    counter(r)=get(get(r,"hint",Dict()),"group",nothing)
    groups=filter(!isnothing,[counter(signal);counter.(chosen)])
    length(unique(groups))<=1
end

function permutation(order,target)
    allunique(order) && sort(collect(order))==sort(collect(target)) || throw(ArgumentError("Incompatible axes"))
    forward=[findfirst(==(c),order) for c in target]
    (;forward,inverse=invperm(forward))
end
end
