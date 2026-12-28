# Loaded only by the calibration worker and numerical tests.
module Calibration
using LinearAlgebra
import FFTW, MRICoilSensitivities, MRIReco
using ..MRDReader

struct Rejected <: Exception
    reason::Symbol
end
check(condition,reason) = condition || throw(Rejected(reason))

# Rows are observations. With C = N' * N / (m-1), whiten on the right.
function whitening(covariance,nc)
    check(size(covariance)==(nc,nc) && all(isfinite,covariance) &&
          ishermitian(covariance),:covariance)
    eig = eigen(Hermitian(covariance))
    check(minimum(eig.values)>max(0,maximum(eig.values)*1e-6),:covariance)
    W = ComplexF32.(eig.vectors * Diagonal(inv.(sqrt.(eig.values))) * eig.vectors')
    check(all(isfinite,W) && isapprox(W'*ComplexF64.(covariance)*W,I;rtol=2e-4),:covariance)
    W
end

function noise_basis(bytes,key,nc)
    R = MRDReader
    function extract(rows,summary,plans)
        group = findfirst(o->o.key==key,summary.preparation.options)
        check(!isnothing(group) && !isnothing(plans[group]),:noise)
        ref = rows[first(plans[group]).index].head
        check(ref.active_channels==nc && sum(count_ones,ref.channel_mask)==nc &&
              isfinite(ref.sample_time_us) && ref.sample_time_us>0,:noise)
        count = 0
        gram = zeros(ComplexF64,nc,nc)
        mean = zeros(ComplexF64,1,nc)
        for row in rows
            h = row.head
            R.category(h)==:noise || continue
            check(h.measurement_uid==ref.measurement_uid && h.channel_mask==ref.channel_mask &&
                  h.active_channels==nc && h.sample_time_us==ref.sample_time_us,:noise)
            data = reshape(reinterpret(ComplexF32,vec(row.data)),:,nc)
            lo,hi = 1+Int(h.discard_pre),size(data,1)-Int(h.discard_post)
            check(lo<=hi,:noise)
            a = ComplexF64.(data[lo:hi,:])
            check(all(isfinite,a),:noise)
            # Pool centered scatter, including offsets between profiles. MRIReco
            # expects centered rows and divides by n-1. A singleton has no scatter.
            n = size(a,1)
            center = sum(a;dims=1) ./ n
            a .-= center
            n>1 && (gram .+= (n-1) .* MRIReco.covariance(a))
            delta = center - mean
            gram .+= (count*n/(count+n)) .* (delta'*delta)
            mean .+= (n/(count+n)) .* delta
            count += n
        end
        check(count>=max(64,4nc),:noise)
        c = gram/(count-1)
        whitening(Matrix(Hermitian(c)),nc)
    end
    R.inspect(bytes;consume=extract)
end

function transform(images,rank,W)
    nc = size(images,ndims(images))
    check(2<=rank<=nc,:rank)
    signal = reshape(images,:,nc)
    check(isnothing(W) || (size(W)==(nc,nc) && all(isfinite,W)),:covariance)
    basis = W
    whitened = isnothing(W) ? signal : signal*W
    data = whitened
    if rank<nc
        # Right singular vectors of the (small) channel Gram matrix.
        V = svd(whitened'*whitened).V[:,1:rank]
        basis = isnothing(W) ? V : W*V
        data = whitened*V
    end
    energy = sum(abs2,data)/sum(abs2,whitened)
    check(isfinite(energy) && 0<energy<=1.0001,:signal)
    reshape(data,size(images)[1:end-1]...,rank),basis,min(1f0,energy)
end

function patches(acs)
    m = similar(acs,21^2,16,size(acs,3))
    for j in 1:4, i in 1:4
        @views m[:,i+4*(j-1),:] .= reshape(acs[i:i+20,j:j+20,:],21^2,:)
    end
    reshape(m,21^2,:)
end

function kernels(acs)
    if acs isa Array
        return MRICoilSensitivities.dat2Kernel(acs,(4,4))
    end
    f = svd(patches(acs))
    reshape(copy(f.V),4,4,size(acs,3),:),Array(f.S)
end

# Sum the image-domain kernel projectors. Each FFT spans only x and y.
function projector(kernel,nx,ny,rank)
    nc = size(kernel,3)
    n = nx*ny
    G = fill!(similar(kernel,n,nc,nc),0)
    buf = similar(kernel,nx,ny,nc)
    for j in 1:rank
        fill!(buf,0)
        @views buf[1:4,1:4,:] .= kernel[:,:,:,j]
        g = FFTW.fftshift(FFTW.fft(buf,(1,2)),(1,2))
        G .+= conj.(reshape(g,n,nc,1)) .* reshape(g,n,1,nc)
    end
    G ./= 16f0
end

function dominant(kernel,nx,ny,rank,solver)
    nc = size(kernel,3)
    if isnothing(solver)
        maps,values = MRICoilSensitivities.kernelEig(kernel[:,:,:,1:rank],(nx,ny),1;use_poweriterations=false)
        x = FFTW.fftshift(reshape(maps,nx,ny,nc),(1,2))
        λ = FFTW.fftshift(reshape(values,nx,ny),(1,2))
    else
        G = projector(kernel,nx,ny,rank)
        values,vectors = solver.syevjBatched!('V','U',permutedims(G,(2,3,1)))
        λ = reshape(values[nc:nc,:],nx,ny)
        x = reshape(permutedims(vectors[:,nc:nc,:],(3,1,2)),nx,ny,nc)
    end
    support = λ .> 0.95f0
    count = sum(support)
    check(count>0,:support)
    x .*= cis.(-angle.(x[:,:,1:1]))
    x .*= support
    check(all(isfinite,x) && all(isfinite,λ),:signal)
    x,λ,Int(count)
end

function calibrate(input,rank;W=nothing,device=Array,solver=nothing)
    nx,ny,nc = size(input)
    check(2<=nc<=24 && min(nx,ny)>=24 && iseven(nx) && iseven(ny) &&
          nx*ny*nc^2<=8_388_608,:grid)
    check(all(isfinite,input) && maximum(abs,input)>0,:signal)
    images,T,energy = transform(device(input),rank,isnothing(W) ? nothing : device(W))
    k = FFTW.fftshift(FFTW.fft(FFTW.ifftshift(images,(1,2)),(1,2)),(1,2))
    acs = k[nx÷2-11:nx÷2+12,ny÷2-11:ny÷2+12,:]
    scale = maximum(abs,acs)
    check(isfinite(scale) && scale>0,:signal)
    kernel,S = kernels(acs ./ scale)
    retained = count(>=(0.02f0*first(S)),S)
    check(0<retained<length(S),:rank)
    maps,λ,support = dominant(kernel,nx,ny,retained,solver)
    stats = (;rank,retained,energy,support,whitened=!isnothing(W),spectrum=S./first(S))
    (;images=Array(images),basis=isnothing(T) ? Matrix{ComplexF32}(I,nc,nc) : Array(T),maps=Array(maps),values=Array(λ),stats)
end
end
