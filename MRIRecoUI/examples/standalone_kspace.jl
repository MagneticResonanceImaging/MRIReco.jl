# julia --project=. MRIRecoUI/examples/standalone_kspace.jl [new-folder]
# No scanner header or external sample download is required.
using MRIReco, FFTW, JLD2, LinearAlgebra

function generate(dir, kind)
    mkpath(dir)
    n = 64
    x = collect(-32:31)
    object = Float32[0.35f0*(i^2+j^2<26^2) + 0.65f0*((i+9)^2+(j-8)^2<9^2) +
                     0.3f0*((i-10)^2+(j+6)^2<6^2) for i in x, j in x]
    coils = cat([object .* reshape(ComplexF32.(cispi.(sign*x/96)),:,1) ./ sqrt(2f0)
                  for sign in (-1,1)]...;dims=3)
    if kind == :cartesian
        axes = (1,2)
        signal = fftshift(fft(ifftshift(coils,axes),axes),axes)
    else
        radial = kind == :radial
        ns,np = radial ? (64,96) : (192,16)
        signal = zeros(ComplexF32,ns,np,2)
        open(joinpath(dir,"trajectory.csv"),"w") do io
            println(io,"profile,sample,kx,ky")
            for p in 1:np, s in 1:ns
                t = (s-1)/ns
                r = radial ? t-0.5 : 0.49t
                turns = radial ? (p-1)/(2np) : (p-1)/np+8t
                kx,ky = Float32.(r .* (cospi(2turns),sinpi(2turns)))
                println(io,join((p,s,kx,ky),','))
                # Exact Fourier samples of this small teaching object.
                fx = ComplexF32.(cispi.(-2kx*x))
                fy = ComplexF32.(cispi.(-2ky*x))
                for c in 1:2
                    signal[s,p,c] = transpose(fx)*view(coils,:,:,c)*fy
                end
            end
        end
    end
    jldsave(joinpath(dir,"signal.jld2");signal)
    object
end

function reconstruct_file(file; coordinates=nothing, grid=nothing, fov=(140.,140.,10.))
    signal = load(file,"signal") # centered samples × profiles × receivers
    ndims(signal)==3 && eltype(signal)<:Complex && all(isfinite,signal) || error("Invalid signal")
    ns,np,nc = size(signal)
    if isnothing(coordinates)
        grid = (ns,np)
        tr = CartesianTrajectory(Float32,np,ns)
    else
        isnothing(grid) && error("Provide the reconstruction grid")
        nodes = Matrix{Float32}(undef,2,ns*np)
        open(coordinates) do io
            readline(io)=="profile,sample,kx,ky" || error("Unexpected CSV header")
            for j in 1:ns*np
                fields = split(readline(io),',')
                length(fields)==4 || error("Expected four fields")
                p,s = parse.(Int,fields[1:2])
                (p,s)==(div(j-1,ns)+1,mod(j-1,ns)+1) || error("Wrong ADC order")
                nodes[:,j] = parse.(Float32,fields[3:4])
            end
            eof(io) || error("Extra coordinates")
        end
        all(v->isfinite(v) && abs(v)<=0.5,nodes) || error("Expected cycles per pixel")
        tr = Trajectory(nodes,np,ns;circular=true)
    end
    samples = reshape([reshape(ComplexF32.(signal),:,nc)],1,1,1)
    acq = AcquisitionData([tr],samples;encodingSize=grid,fov=fov)
    coil_images = reshape(Array(parent(reconstruction(acq,Dict{Symbol,Any}(
        :reco=>"direct",:reconSize=>grid)))),grid...,nc)
    sqrt.(dropdims(sum(abs2,coil_images;dims=3);dims=3))
end

function run_examples(root)
    for kind in (:cartesian,:radial,:spiral)
        dir = joinpath(root,string(kind))
        ispath(dir) && error("Use an empty destination to avoid overwriting files")
        expected = generate(dir,kind)
        path = kind==:cartesian ? nothing : joinpath(dir,"trajectory.csv")
        rss = reconstruct_file(joinpath(dir,"signal.jld2");coordinates=path,grid=(64,64))
        score = dot(expected,rss)/(norm(expected)*norm(rss))
        println(kind," · ",size(rss)," · magnitude cosine similarity ",score)
        @assert all(isfinite,rss) && score>0.90
        mkpath(joinpath(root,"results"))
        jldsave(joinpath(root,"results",string(kind)*".jld2");rss)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    root = isempty(ARGS) ? mktempdir(;cleanup=false) : abspath(only(ARGS))
    println("Example folder · ",root)
    run_examples(root)
end
