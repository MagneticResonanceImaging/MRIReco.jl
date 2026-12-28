# Compute on the original complex plane before applying any display window.
function delta(x,y,pa,pb,phase)
    phase || return abs.(abs.(x) .- abs.(y))
    arc = abs.(angle.(x) .- angle.(y))
    @. ifelse((abs(x)<=pa*1f-5) | (abs(y)<=pb*1f-5),0f0,min(arc,Float32(2pi)-arc))
end
