# Only this process loads the worker-specific numerical modules.
include("../cuda/environment.jl")
const UI_DIR = dirname(@__DIR__)
if get(ENV, "MRIRECOUI_INTEGRATED", "0") == "1"
    import MRIReco
    const MRIRecoUI = MRIReco._ui_module()
else
    import MRIRecoUI
end

# Reject a different engine before reading inputs. Direct CLI fixtures have no parent.
if haskey(ENV, "MRIRECOUI_ENGINE") || haskey(ENV, "MRIRECOUI_PRESET")
    MRIRecoUI.verify_engine(get(ENV, "MRIRECOUI_ENGINE", ""), get(ENV, "MRIRECOUI_PRESET", ""))
end
