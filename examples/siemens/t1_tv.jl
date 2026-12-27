using MRIReco, FFTW, LinearAlgebra

# Dual projected gradient for complex isotropic TV with zero flux at the edges.
# In 3D the squared norm of the forward difference operator is bounded by 12.
function _prox3!(out, input, dual, weight, steps)
    dx,dy,dz = dual
    fill!(dx,0); fill!(dy,0); fill!(dz,0)
    nx,ny,nz = size(input)
    for it in 0:steps
        Threads.@threads for k in 1:nz
            @inbounds for j in 1:ny, i in 1:nx
                v = dx[i,j,k]+dy[i,j,k]+dz[i,j,k]
                i>1 && (v-=dx[i-1,j,k])
                j>1 && (v-=dy[i,j-1,k])
                k>1 && (v-=dz[i,j,k-1])
                out[i,j,k] = input[i,j,k]+v
            end
        end
        it==steps && break
        Threads.@threads for k in 1:nz
            @inbounds for j in 1:ny, i in 1:nx
                v = out[i,j,k]
                a = dx[i,j,k]+(out[min(i+1,nx),j,k]-v)/12
                b = dy[i,j,k]+(out[i,min(j+1,ny),k]-v)/12
                c = dz[i,j,k]+(out[i,j,min(k+1,nz)]-v)/12
                s = weight/max(weight,sqrt(abs2(a)+abs2(b)+abs2(c)))
                dx[i,j,k]=a*s; dy[i,j,k]=b*s; dz[i,j,k]=c*s
            end
        end
    end
    out
end

"""
    cartesian_tv3d(acq, maps, initial; fraction=0.02, iterations=4, inner=8)

Single-volume, single-contrast Cartesian reconstruction. Apply one coil's FFT
at a time, retaining the measured sample mask. Each proximal gradient step
uses complex 3D TV. The penalty is relative to the initial image's 99.7th
magnitude percentile. The maps must be normalized pointwise.
"""
function cartesian_tv3d(acq, maps, initial; fraction=0.02, iterations=4, inner=8)
    shape = encodingSize(acq)
    length(shape)==3 && isCartesian(trajectory(acq)) && length(acq.kdata)==1 ||
        error("Expected a single Cartesian 3D acquisition")
    data = only(acq.kdata)
    idx = only(acq.subsampleIndices)
    size(maps)==(shape...,size(data,2)) && length(initial)==prod(shape) ||
        throw(DimensionMismatch("Inconsistent volume or coil maps"))
    maximum(sum(abs2,maps;dims=4)) <= 1.0001 || error("Normalize coil maps first")
    fraction>0 && iterations>0 && inner>0 || error("Positive parameters required")
    x = reshape(copy(initial),shape)
    nx,ny,nz=shape
    T=real(eltype(x))
    weight=T(fraction)*partialsort!(abs.(vec(x)),ceil(Int,0.997length(x)))
    isfinite(weight) && weight>0 || error("Invalid initial image")
    work=similar(x)
    tmp=similar(x)
    u=similar(x)
    dual=ntuple(_->similar(x),3)
    # Translate centered sampling indices to the native FFTW grid once.
    linear=LinearIndices(shape)
    cart=CartesianIndices(shape)
    native=map(idx) do j
        i=cart[j]
        linear[mod1(i[1]-nx÷2,nx),mod1(i[2]-ny÷2,ny),mod1(i[3]-nz÷2,nz)]
    end
    forward=plan_fft!(work)
    backward=plan_ifft!(work)
    for it in 1:iterations
        copyto!(u,x)
        for c in Base.axes(data,2)
            m=view(maps,:,:,:,c)
            @. tmp=m*x
            FFTW.ifftshift!(work,tmp)
            forward*work
            fill!(tmp,0)
            @inbounds for j in eachindex(native)
                q=native[j]
                tmp[q]=work[q]-data[j,c]
            end
            copyto!(work,tmp)
            backward*work
            FFTW.fftshift!(tmp,work)
            @. u-=conj(m)*tmp
        end
        _prox3!(x,u,dual,weight,inner)
    end
    x
end
