# Translation-only enhanced correlation coefficient registration. Following
# DIIA's joint UTE convention, q is the backward sampling offset. Return the
# opposite displacement, in MRIReco array order, for the Fourier shift.
module EchoRegistration
using LinearAlgebra: dot, norm, cond

struct Unreliable <: Exception end
require(ok) = ok || throw(Unreliable())

function correlation(a,b)
    x,y = Float64.(abs.(a)),Float64.(abs.(b))
    x .-= sum(x)/length(x)
    y .-= sum(y)/length(y)
    value = dot(x,y)/(norm(x)*norm(y))
    require(isfinite(value))
    clamp(value,-1.,1.)
end

function contrast(image)
    v = Float64.(abs.(image))
    lo,hi = extrema(v)
    require(isfinite(hi) && hi>lo)
    round.((v .- lo) .* (255/(hi-lo)))
end

function bilinear(a,i,j,u,v)
    (1-v)*((1-u)*a[i,j]+u*a[i+1,j])+v*((1-u)*a[i,j+1]+u*a[i+1,j+1])
end

function estimate(reference,moving;limit=6.,iterations=500,tolerance=1e-5)
    nx,ny = size(reference)
    require(size(reference)==size(moving) && min(nx,ny)>=8)
    fixed,source = contrast(reference),contrast(moving)
    dx = (circshift(source,(-1,0))-circshift(source,(1,0)))/2
    dy = (circshift(source,(0,-1))-circshift(source,(0,1)))/2
    buffer = Matrix{Float64}(undef,length(source),4)
    q = zeros(2)
    for k in 1:iterations
        n=0
        for j in 2:ny-1, i in 2:nx-1
            x,y = i+q[1],j+q[2]
            2<=x<nx-1 && 2<=y<ny-1 || continue
            a,b = floor(Int,x),floor(Int,y)
            n+=1
            buffer[n,1]=fixed[i,j]
            for (c,array) in enumerate((source,dx,dy))
                buffer[n,c+1]=bilinear(array,a,b,x-a,y-b)
            end
        end
        require(n>=16)
        z = view(buffer,1:n,:)
        z .-= sum(z;dims=1)./n
        t,w = view(z,:,1),view(z,:,2)
        g = view(z,:,3:4)
        h = g'*g
        require(cond(h)<1e10)
        a,b = g'*w,g'*t
        projection = h\a
        gain = (dot(w,w)-dot(a,projection))/(dot(w,t)-dot(b,projection))
        require(isfinite(gain) && gain>0)
        step = h\(gain*b-a)
        q .+= step
        require(norm(q)<=limit)
        norm(step)<tolerance && return (;dx=-q[1],dy=-q[2],iterations=k)
    end
    throw(Unreliable())
end

function translate(signal,nodes,shift,D=Array)
    k = reshape(nodes,2,:)
    require(size(k,2)==size(signal,1))
    x,y = D(k[1,:]),D(k[2,:])
    dx,dy = Float32(shift.dx),Float32(shift.dy)
    phase = @. -2f0*Float32(pi)*(dx*x+dy*y)
    ramp = complex.(cos.(phase),sin.(phase))
    Array(D(signal).*ramp)
end
end
