# Shared by numerical workers and the self-contained practice recipe.
module RecoContract
import MRIReco
const M = MRIReco

struct Request{A,G,C}
    acquisition::A
    grid::G
    channels::C
    method::Symbol
    device::Symbol
    route::Symbol
end

# Only prepared, single-group signals enter this boundary. Slice stacks keep
# one matrix per slice. A 3D acquisition has one matrix for the whole volume.
function acquisition(tr, data, grid; fov=nothing)
    length(grid) in (2,3) && all(>(0), grid) || error("Check the reconstruction grid.")
    ndims(data)==3 && size(data,1)==size(data,3)==1 && !isempty(data) ||
        error("Select a single contrast and repetition.")
    length(grid)==2 || size(data,2)==1 || error("Check the partition and slice axes.")
    nodes = M.kspaceNodes(tr)
    size(nodes,1)==length(grid) && size(nodes,2)==tr.numProfiles*tr.numSamplingPerProfile*tr.numSlices ||
        error("Trajectory dimensions do not match the grid and sample count.")
    if M.isCartesian(tr)
        shape = (tr.numSamplingPerProfile,tr.numProfiles,tr.numSlices)
        shape==(length(grid)==2 ? (grid...,1) : grid) || error("Check Cartesian coverage and axis order.")
    end
    length(tr.times)==size(nodes,2) && all(isfinite,tr.times) || error("Check ADC timing.")
    nc = size(first(data),2)
    nc>0 && all(x -> size(x)==(size(nodes,2),nc) && eltype(x)<:Complex, data) ||
        error("Check the sample axis and recorded channel columns.")
    all(isfinite,nodes) && all(x -> all(isfinite,x),data) || error("Check signal and trajectory values.")
    if isnothing(fov)
        return M.AcquisitionData([tr],data;encodingSize=grid)
    end
    length(fov)==3 && all(x -> isfinite(x) && x>0, fov) || error("Check the field of view in mm.")
    M.AcquisitionData([tr],data;encodingSize=grid,fov=Tuple(Float64.(fov)))
end

function radial(signal,nodes,t,dims,fov)
    isnothing(t.radialBlock) && size(nodes)==(2,t.ns,t.np) && t.ns*t.np==t.count==size(signal,1) ||
        error("Check radial sample order and trajectory dimensions.")
    isfinite(t.dwell) && t.dwell>0 || error("Check the ADC dwell time.")
    tr = M.Trajectory(reshape(nodes,2,:),t.np,t.ns;circular=true,AQ=t.ns*t.dwell*1e-6)
    acquisition(tr,reshape([signal],1,1,1),dims;fov)
end

device(gpu) = isnothing(gpu) ? :cpu : :cuda

# A closed set of options prevents a typo or an unsupported structural
# override from being silently ignored by dictionary dispatch.
function request(acq, gpu=nothing; method=:direct, options=(), channels=1:M.numChannels(acq),
                 checked_density=false)
    grid = M.encodingSize(acq)
    method in (:direct,:radial3d,:spiral3d,:field,:sense,:tv) || error("Choose a supported reconstruction method.")
    length(channels)==M.numChannels(acq)==length(unique(channels)) || error("Check the channel order.")
    route = if method != :direct || !isnothing(gpu)
        :operators
    elseif checked_density
        !M.isCartesian(M.trajectory(acq)) && length(grid)==2 && M.numSlices(acq)==1 ||
            error("Select one non-Cartesian plane for density validation.")
        :checked_adjoint
    elseif isdefined(M,:MRIRecoPlan)
        :plan
    else
        :dictionary
    end
    seen = Set{Symbol}()
    for (key,value) in options
        key in seen && error("Remove duplicate reconstruction options.")
        key in (:reconSize,:device,:method) || error("This reconstruction option is unsupported.")
        push!(seen,key)
        expected = key==:reconSize ? grid : key==:device ? device(gpu) : method
        value === expected || error("The selected settings have changed. Review the acquisition and device.")
    end
    Request(acq,grid,Tuple(channels),method,device(gpu),route)
end

function execute(f, r::Request, gpu=nothing; current=()->true)
    current() || error("The acquisition selection changed.")
    r.device==device(gpu) || error("The selected device changed.")
    result = f(r.acquisition)
    current() || error("The acquisition selection changed.")
    result
end

function direct_algorithm(grid; cmap=nothing)
    # A package path bypasses user-added plan search directories. Build per job.
    path = joinpath(pkgdir(M), "reco_plans", "direct.toml")
    isfile(path) || error("The bundled direct preset is missing. Check the MRIReco installation.")
    plan = M.MRIRecoPlan(path; reconSize=grid, arrayType=Array, cmap)
    algorithm = M.build(plan)
    algorithm isa M.DirectMRIReco || error("Expected the MRIReco direct algorithm.")
    p = algorithm.parameter
    p isa M.DirectMRIRecoParameter && p.reconSize===grid && p.arrayType===Array &&
        isnothing(p.weights) && p.cmap===cmap ||
        error("The direct preset did not apply the requested CPU settings.")
    algorithm
end

# The native preset does not expose its density before multiplication. Acquired
# 2D spokes require a positive, finite vector in ADC order before the adjoint.
function checked_adjoint(a, grid, stage, density)
    w = only(density(a,grid))
    tr = M.trajectory(a)
    length(w)==size(M.kspaceNodes(tr),2) && all(x->isfinite(x) && isreal(x) && real(x)>0,w) ||
        error("Invalid sampling density")
    stage("adjoint")
    op = adjoint(only(M.encodingOps_simple(a,grid;slice=1)))
    dcf = w .^ 2
    nc = M.numChannels(a)
    image = Array{eltype(w)}(undef,grid...,1,1,nc,1)
    for c in 1:nc
        plane = reshape(op * (M.kData(a,1,c,1,rep=1) .* dcf), grid)
        M.isCircular(tr) && M.circularShutter!(plane,1.0)
        @views image[:,:,1,1,c,1] .= plane
    end
    image
end

function native_direct(acq; checked_density=false, stage=identity)
    r = request(acq; checked_density)
    M.numContrasts(acq)==M.numRepetitions(acq)==1 || error("Select one acquisition group.")
    execute(r) do a
        image = if r.route==:checked_adjoint
            checked_adjoint(a,r.grid,stage,M.samplingDensity)
        else
            M.isCartesian(M.trajectory(a)) || stage("adjoint")
            if r.route==:plan
                parent(M.reconstruct(direct_algorithm(r.grid),a))
            else
                # Released engines without MRIRecoPlan only. Never retry a failed plan.
                parent(MRIReco.reconstruction(a,Dict{Symbol,Any}(:reco=>"direct",:reconSize=>r.grid)))
            end
        end
        nz = length(r.grid)==3 ? r.grid[3] : M.numSlices(a)
        size(image)==(r.grid[1],r.grid[2],nz,1,length(r.channels),1) && eltype(image)<:Complex && all(isfinite,image) ||
            error("Unexpected complex reconstruction axes or values.")
        image
    end
end

function gpu_direct(acq, gpu, stage; combine=true)
    r = request(acq,gpu)
    r.device==:cuda || error("Select a GPU before requesting device execution.")
    execute(r,gpu) do a
        gpu.direct(a,stage;combine)
    end
end

function result(volume)
    ndims(volume)==3 && !isempty(volume) && eltype(volume)<:Complex && all(isfinite,volume) ||
        error("Expected a finite complex image stack.")
    volume
end
end
