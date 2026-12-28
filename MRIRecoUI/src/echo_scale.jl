# Acquisition codes and display windows have different denominators.
function echo_scale(images,percentile;shared=true)
    2<=length(images)<=100 && 0<percentile<=100 || error("Invalid series")
    all(a->size(a)==size(first(images)) && all(isfinite,a),images) || error("Invalid images")
    peak = maximum(a->Float64(maximum(abs,a)),images)
    peak>0 || error("Empty signal")
    function level(image)
        values = sort!(vec(abs.(image)))
        x = 1+(length(values)-1)*(percentile/100)
        i = floor(Int,x)
        a,b = Float64(values[i]),Float64(values[ceil(Int,x)])
        a+(x-i)*(b-a)
    end
    if !shared
        peaks=[Float64(maximum(abs,a)) for a in images]
        all(>(0),peaks) || error("Empty image")
        windows=[w>0 ? w : p for (w,p) in zip(level.(images),peaks)]
        return (;shared,peak=peaks,gain=65535 ./ peaks,window=windows,percentile)
    end
    window = maximum(level,images)
    (;shared,peak,gain=65535/peak,window=window>0 ? window : peak,percentile)
end

function echo_codes(image,scale)
    # DIIA truncates the unsigned magnitude after clipping.
    map(x->trunc(UInt16,clamp(Float64(abs(x))/scale.peak*65535,0,65535)),image)
end
