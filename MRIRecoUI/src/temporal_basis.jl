# Basis rows follow confirmed increasing TE. Bins must partition that order.
function temporal_spec(model,n)
    2<=n<=8 || error("Select two to eight echoes")
    model=="full" && return (;rank=n,bins=Int[])
    if occursin(r"^poly-[1-7]$",model)
        rank=parse(Int,last(model,1))
        rank<n || error("Reduce the basis rank")
        return (;rank,bins=Int[])
    end
    occursin(r"^bins-[1-8](\.[1-8]){1,7}$",model) || error("Invalid temporal basis")
    bins=parse.(Int,split(model[6:end],'.'))
    length(bins)==n && first(bins)==1 && all(in(0:1),diff(bins)) && last(bins)<n ||
        error("Use consecutive bins in TE order and combine at least two echoes")
    (;rank=last(bins),bins)
end
