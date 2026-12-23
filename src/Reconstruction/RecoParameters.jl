export defaultRecoParams

"""
    defaultRecoParams() -> Dict{Symbol, Any}

Return the default parameters of [`reconstruction`](@ref): `:reco => "direct"`, `:penalties => [L1(0.0)]`,
`:normalizeReg => NoNormalization()`, `:solver => ADMM`, `:iterations => 30` and `:arrayType => Array`.
`reconstruction` merges the given dictionary into them.
"""
function defaultRecoParams()
  params = Dict{Symbol,Any}()
  params[:reco] = "direct"
  params[:penalties] = [L1(0.0)]
  params[:normalizeReg] = NoNormalization()
  params[:solver] = ADMM
  params[:iterations] = 30
  params[:arrayType] = Array

  return params
end

function setupDirectReco(acqData::AcquisitionData{T}, recoParams::Dict) where T
  reconSize = recoParams[:reconSize]
  weights = samplingDensity(acqData, recoParams[:reconSize])
  # field map
  cmap = get(recoParams, :cmap, Complex{T}[])

  arrayType = get(recoParams, :arrayType, Array)
  S = typeof(arrayType{Complex{T}}(undef, 0))

  return reconSize, weights, cmap, arrayType, S
end


function setupPlanReco!(acqData::AcquisitionData{T}, recoParams::Dict) where T
  method = pop!(recoParams, :reco)
  # If a user provides custom inputs we need to change the underlying default plan templates
  # for that we update the param keywords. RecoPlans are set before other keywords, i.e.
  # if a user sets weights and we update weightingParams to be CustomWeightingParameters, the appropriate
  # weight fields of the CustomWeightingParameters will be filled

  # Weighting
  # Custom weighting or density sampling or uniform sampling
  if haskey(recoParams, :weights)
    recoParams[:weightingParams] = RecoPlan(CustomWeightingParameters)
  elseif !get(recoParams, :densityWeighting, true)
    recoParams[:weightingParams] = RecoPlan(UniformWeightingParameters)
  end

  # Penalties and constraints are terms of TomographicProblems
  haskey(recoParams, :reg) && throw(ArgumentError(
    "`:reg` is replaced by `:penalties` and `:constraints` with the terms of TomographicProblems.jl, for example " *
    "`:penalties => [L1(1e-3)]` for `L1Regularization(1e-3)`, `TV(1e-3; dims = (:x, :y))` for " *
    "`TVRegularization(1e-3; shape)` and `:constraints => [PositiveProjection()]` for `PositiveRegularization()`"))

  # EncodingOps: Custom or not
  if haskey(recoParams, :encodingOps)
    recoParams[:encodingParams] = RecoPlan(CustomEncodingParameters)
    arrayType = get(recoParams, :arrayType, Array)
    if arrayType != Array
      recoParams[:encodingOps] = map(op -> adapt(arrayType, op), recoParams[:encodingOps])
    end
  end

  # Default behaviour of all other parameters from setupIterative and setupDirect should be
  # encoded in the actual parameter behaviour

  plan = MRIRecoPlan(method)
  structural = filter(kv -> isstructural(last(kv)), recoParams)
  setAll!(plan; structural...)

  # The dict carries keys the chosen reconstruction does not use, at least the defaults for
  # iterative solvers. Like the keyword interface before, skip them without a warning.
  known = planProperties(plan)
  values = filter(kv -> !isstructural(last(kv)) && first(kv) in known, recoParams)
  ignored = setdiff(keys(recoParams), keys(structural), keys(values))
  isempty(ignored) || @debug "Parameters not used by reconstruction \"$method\"" ignored
  setAll!(plan; values...)
  return plan
end

isstructural(value) = value isa Union{AbstractImageReconstructionAlgorithm, AbstractImageReconstructionParameters, AbstractRecoPlan}

function planProperties(plan::AbstractRecoPlan, names = Set{Symbol}())
  for name in propertynames(plan)
    push!(names, name)
    value = getproperty(plan, name)
    if value isa AbstractRecoPlan
      planProperties(value, names)
    elseif value isa AbstractArray{<:AbstractRecoPlan}
      foreach(p -> planProperties(p, names), value)
    end
  end
  return names
end


# convenience methods
volumeSize(reconSize::NTuple{2,Int}, numSlice::Int) = (reconSize..., numSlice)
volumeSize(reconSize::NTuple{3,Int}, numSlice::Int) = reconSize

scheduler(::Type{<:AbstractArray}) = DynamicScheduler()
copyOpsFn(::Type{<:AbstractArray}) = copy
# TODO also set nfftParams with new lower bound to MRIOperators 0.4.2
normalOpParams(::Type{aT}) where aT <: AbstractArray = (; :copyOpsFn => copyOpsFn(aT), MRIOperators.fftParams(aT)...)

scheduler(f::Function) = scheduler(f{Complex{Float32}}(undef, 0))
copyOpsFn(f::Function) = copyOpsFn(f{Complex{Float32}}(undef, 0))
normalOpParams(f::Function) = normalOpParams(f{Complex{Float32}}(undef, 0))