# Included in the synthetic worker and in its standalone Julia recipe.
import Random

include("lab_options.jl")

function lab_lines(o)
    o.family=="regular" && return collect(1:o.factor:128)
    # Shuffle the outer lines independently of the noise stream. Preserve central k-space.
    outer=setdiff(1:128,61:68)
    state=o.seed
    for i in length(outer):-1:2
        state=mod(1664525*state+1013904223,2^32)
        j=1+div(i*state,2^32)
        outer[i],outer[j]=outer[j],outer[i]
    end
    sort!([collect(61:68);outer[1:128÷o.factor-8]])
end

function lab_nodes(o)
    spiral=o.family=="spiral"
    ns,np=spiral ? (768,32÷o.factor) : (128,192÷o.factor)
    nodes=Matrix{Float32}(undef,2,ns*np)
    for p in 0:np-1, i in 0:ns-1
        u=i/ns
        r=spiral ? u/2 : u-0.5
        a=spiral ? 2*(p/np+3u) : p/np
        nodes[:,p*ns+i+1].=(r*cospi(a),r*sinpi(a))
    end
    (;nodes,ns,np)
end

function lab_noise!(signal,o)
    o.noise==0 && return signal
    rms=sqrt(sum(abs2,signal)/length(signal))
    rng=Random.MersenneTwister(o.seed)
    signal .+= Float32(rms*o.noise/100) .* randn(rng,ComplexF32,size(signal))
end

function lab_noncart(source,o,stage)
    stage("coordinates")
    dims=size(source)[1:2]
    (;nodes,ns,np)=lab_nodes(o)
    M=MRIReco
    tr=M.Trajectory(nodes,np,ns;circular=true,AQ=ns*2e-6)
    data=[zeros(ComplexF32,ns*np,1) for _ in 1:1, z in axes(source,3), _ in 1:1]
    acquisition()=RecoContract.acquisition(tr,data,dims;fov=(200.0,200.0,1.0))
    gpu=accelerator[]
    D=isnothing(gpu) ? Array : gpu.C
    S=typeof(D{ComplexF32}(undef,0))
    op=only(M.encodingOps_simple(acquisition(),dims;slice=1,S))
    signal=hcat([Array(op*D(vec(source[:,:,z]))) for z in axes(source,3)]...)
    lab_noise!(signal,o)
    for z in axes(source,3)
        data[1,z,1][:,1]=signal[:,z]
    end
    acq=acquisition()
    stage("density")
    volume=if isnothing(gpu)
        reshape(RecoContract.native_direct(acq;stage),size(source))
    else
        Array(RecoContract.gpu_direct(acq,gpu,stage))
    end
    all(isfinite,volume) && maximum(abs,volume)>0 || error("Invalid sampling result")
    (;source,k=signal,volume,nodes)
end
