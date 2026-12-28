# Integrated launcher validation

Run from a checkout that includes the integrated launcher. Use a disposable environment to verify that only MRIReco is needed as a direct dependency.

```julia
using Pkg
checkout = pwd()
Pkg.activate(; temp=true)
Pkg.develop(path=checkout)
using MRIReco
@assert isnothing(MRIReco._ui_backend[])
include(joinpath(checkout, "test", "testUI.jl"))
```

The tests start the browser service without opening a tab. They verify validation, loopback addressing, port fallback while a listener is active, private link rotation, lifecycle, working assets, a five-slice CPU reconstruction in the child process and preservation of the caller's project and load path. Julia 1.12 and later also exercise CLI argument handling.

## Windows validation

| Check | Result |
| --- | --- |
| Julia 1.10.14, new project with cached dependencies | 18 checks passed |
| Julia 1.13.5, new project with cached dependencies | 23 checks passed |
| Julia 1.13.5 default environment, launched outside the checkout | Automatic NVIDIA GeForce RTX 4060 discovery and CUDA phantom reconstruction completed without CPU retry |
| Dedicated CUDA project without a manifest | Instantiated with locally cached packages, detected the RTX 4060 |
| Julia app | Installed with Pkg.Apps.develop and verified mrireco --help |
| Chromium workspace test | Passed sidebar visibility, ordering, array preparation and Siemens selection using the test picker |
| Interactive launch | Browser opened and connected to the loopback server on port 8080 |

For a manual desktop check, choose **Select file** and **Select folder** in turn. Verify the dialog opens over the browser, accepts a selection and returns to the original workspace when cancelled. On Windows the picker attempts to restore and raise its own modal dialog for up to three seconds. The operating system controls final activation. Confirm **Siemens data** appears in the **Guided practice** sidebar only.

Use synthetic fixtures for published tests. Keep local scan files, temporary environments, pairing links and diagnostic logs outside Git.
