export reconstruction
"""
    reconstruction(acqData::AcquisitionData, recoParams::Dict)

Deprecated, use [`reconstruct`](@ref): the entry `:reco` of the dictionary is its name, `"direct"` by default, and the other
entries are its keywords. They have the names and values that `MRIReco.help(name)` lists.
"""
function reconstruction(acqData::AcquisitionData, recoParams::Dict)
  name = get(recoParams, :reco, "direct")
  @warn "`reconstruction(acqData, params)` is deprecated, use `reconstruct(\"$name\", acqData; kwargs...)`. " *
        "`MRIReco.help(\"$name\")` lists the keywords." maxlog = 1
  return reconstruct(name, acqData; filter(entry -> first(entry) != :reco, recoParams)...)
end
