# Acquisition centers in LPS millimeters. Never infer axes from the matrix.
function spatial_pose(h)
    center,x,y,z = map(v->Tuple(Float64.(v)),(h.position,h.read_dir,h.phase_dir,h.slice_dir))
    all(isfinite,center) && maximum(abs,center)<=1e5 || return nothing
    all(v->abs(sum(abs2,v)-1)<1e-5,(x,y)) && abs(sum(x.*y))<1e-5 || return nothing
    normal = (x[2]*y[3]-x[3]*y[2],x[3]*y[1]-x[1]*y[3],x[1]*y[2]-x[2]*y[1])
    if all(iszero,z)
        z=nothing
    elseif min(maximum(abs,z.-normal),maximum(abs,z.+normal))>1e-5
        return nothing
    end
    (;center,x,y,z)
end

function same_pose(a,b)
    (isnothing(a) || isnothing(b)) && return a===b
    maximum(abs,a.center.-b.center)<=0.001 && maximum(abs,a.x.-b.x)<=1e-6 &&
        maximum(abs,a.y.-b.y)<=1e-6 && (isnothing(a.z) || isnothing(b.z) ?
        a.z===b.z : maximum(abs,a.z.-b.z)<=1e-6)
end
