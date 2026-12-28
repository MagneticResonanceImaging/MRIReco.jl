function lab_options(args)
    length(args) in (4,8) || throw(ArgumentError("Expected sampling or echo train parameters"))
    family=String(args[1])
    all(x->occursin(r"^[0-9]{1,6}$",x),args[2:end]) || throw(ArgumentError("Expected integers"))
    factor,noise,seed=parse.(Int,args[2:4])
    family in ("regular","random","radial","spiral") && factor in (1,2,4,8) &&
        0<=noise<=50 && 0<=seed<=999999 || throw(ArgumentError("Invalid sampling settings"))
    base=(;family,factor,noise,seed)
    length(args)==4 && return base
    spacing,t2,tr,t1=parse.(Int,args[5:8])
    1<=spacing<=200 && 5<=t2<=1000 && 5spacing<=tr<=20000 && 10<=t1<=10000 ||
        throw(ArgumentError("Invalid synthetic echo timing"))
    (;base...,spacing,t2,tr,t1)
end
