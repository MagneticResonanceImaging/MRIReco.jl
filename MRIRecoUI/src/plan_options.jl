# Fixed vocabulary. Never resolve a browser-supplied Julia name.
function plan_options(weighting,normalization,penalty,admm,grid)
    weighting in ("density","uniform") && normalization in ("measurement","absolute") &&
        (admm ? penalty in ("tv","wavelet","pnp") : penalty=="l2") || error("Incompatible solver plan")
    penalty=="pnp" && normalization!="absolute" && error("PnP requires absolute scaling")
    if penalty=="wavelet"
        length(grid)==2 && all(n->iseven(n) && n>=8,grid) || error("Wavelets need an even 2D grid of at least 8 × 8")
    end
    (;weighting=String(weighting),normalization=String(normalization),penalty=String(penalty))
end

function plan_request(text,method,tv,opt)
    requested=startswith(text,"plan/")
    if requested
        header,text=split(text,'|';limit=2)
        parts=split(header,'/')
        length(parts)==4 && method!="raw" || error("Select an iterative method")
        options=plan_options(parts[2],parts[3],parts[4],!isnothing(tv),(opt.nx,opt.ny))
    else
        options=plan_options("density","measurement",isnothing(tv) ? "l2" : "tv",!isnothing(tv),())
    end
    (;field_config(text,opt)...,options)
end

wavelet_plan(x)=get(get(x,:options,(;)),:penalty,"")=="wavelet"
pnp_plan(x)=get(get(x,:options,(;)),:penalty,"")=="pnp"
iterative_label(x)=pnp_plan(x) ? "PnP" : isnothing(x.tv) ? "CG-SENSE" : wavelet_plan(x) ? "CS-Wavelet" : "CS-TV"
