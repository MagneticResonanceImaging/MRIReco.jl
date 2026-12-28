# Preparing reconstruction requests

MRIRecoUI calls MRIReco from a private Julia worker. The same preparation code serves guided exercises, selected MRD groups, Siemens radial measurements, normalized arrays and replayed projects. Existing file readers still validate headers, sampling order, geometry and file revisions before reconstruction. Arrays pass through the existing private MRD staging path. A saved project reuses the corresponding worker after its input bindings are checked.

## Before running

Check the selected acquisition, spatial dimensions, field of view and recorded channel count. A receiver column represents one recorded channel. An array with transposed sample and channel axes needs correction during import. For radial data, confirm the coordinates match the acquired ADC order. Different shapes can have the same element count.

The worker accepts one contrast and repetition at a time. A 2D slice stack uses one signal matrix per slice. A 3D volume uses one matrix with all partitions. The shared preparation function checks finite complex data, sample counts, trajectory dimensions, timing and supplied field of view in mm. A 2D radial trajectory uses the supplied dwell in microseconds to construct its readout duration in seconds. The original signal and trajectory are not reordered here.

## Developer reference

The worker loads `src/reconstruction_contract.jl` in the Phantom module so that exported Julia recipes can embed the same implementation without importing the browser server.

|Function|Responsibility|
|---|---|
|`acquisition`|Construct MRIReco.AcquisitionData from one validated group.|
|`radial`|Share the 2D ADC and trajectory assembly between direct and iterative reconstruction.|
|`request`|Bind the grid, channel order, method, CPU or CUDA selection and execution route.|
|`execute`|Check the device and optional selection guard around one worker callback.|
|`native_direct`|Select the direct CPU route and verify six output axes.|
|`gpu_direct`|Call the existing CUDA adapter with the requested channel combination.|
|`result`|Check a finite complex viewer stack before writing the binary response.|

The common option list accepts assertions about `reconSize`, `method` and `device`. Duplicate, unknown or conflicting options fail before dispatch. In particular, this interface cannot inject custom weights, arbitrary presets or executable Julia code. Method-specific controls remain with their existing validators. The solver worker verifies the field and controls envelope and checks the selected grid and device. A change to the selection or source invalidates publication through the existing session and worker checks.

Cartesian native output keeps x, y, slice or partition, contrast, channel and repetition axes until display packing. The viewer receives a three-dimensional stack. Multi-channel stacks retain complex channels in addition to the RSS view. Echo ordering, calibration, shared scaling and export remain separate from acquisition assembly.

## Iterative reconstruction

For a single multichannel group, select **CG-SENSE** or **CS-TV** after reviewing the sensitivity maps. The [iterative plan guide](iterative-plans.md) explains which MRIReco components run, how to interpret the route next to the result and how to reproduce the numerical comparisons.

## Direct CPU reconstruction

Choose a file or practice exercise as usual. MRIRecoUI selects the route automatically. To exercise CPU execution in a fresh Julia session with the integrated fork, run

```julia
using MRIReco
server = MRIReco.ui(port=8080, check_cuda=false)
```

Open **Server → Reconstruction engine** to check for `direct`. The normal launcher still prefers CUDA when available. The following rules apply to CPU execution, including an existing CPU retry after a GPU failure.

|Input|Execution|
|---|---|
|Cartesian phantom, coil exercise, prepared Cartesian MRD, normalized Cartesian arrays|Fresh MRIReco direct plan for each job, including stacks and non-cubic volumes.|
|Radial and spiral practice|The same direct plan handles density and the adjoint. The forward simulation still uses MRIReco encoding operators.|
|Acquired 2D radial or UTE data from Siemens, MRD or staged arrays|The checked adjoint adapter validates the density vector before multiplication.|
|Engine without MRIRecoPlan|The dictionary interface handles jobs that would otherwise use the plan. Acquired radial data retain the checked adjoint.|

The worker loads `reco_plans/direct.toml` from the resolved MRIReco package, builds it with the acquisition grid and CPU array type, then verifies the effective grid, array type, default weights and absence of a correction map. An invalid or missing plan on a plan-capable engine stops the job. No browser-supplied plan path is accepted. Each job receives its own algorithm instance.

The direct preset computes density internally. It cannot expose the weights for a preflight check. For acquired radial data the adapter calls MRIReco.samplingDensity once per group, checks one finite, positive real square-root weight per ADC sample and squares the vector once. All channels reuse the same MRIReco encoding operator and density vector. The MRIReco circular shutter runs only for circular trajectories. The common six-axis check precedes RSS and display packing. This preserves phase and relative channel amplitudes.

The [engine panel](engine.md) lists loadable presets independently of the route a job actually uses. See [GPU execution and channel order](gpu-rss.md) for direct CUDA and 3D execution. Field correction, iterative solvers and echo scaling remain separate.

## Tests

Run `julia --startup-file=no --project=. MRIRecoUI/test/direct_plan.jl --integrated` to require plan support. Run `julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/direct_plan.jl` to exercise the standalone environment. The fixtures compare complex values and RSS before display scaling, vary circular support, check channel and slice order, count density calls in the checked adapter and execute an exported radial recipe.

Run `julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/contract.jl` from the repository root. The test executes a self-contained Julia recipe and verifies asymmetric 2D and 3D fixtures, malformed requests, incompatible weights, stale selections and device mismatches.

Run `julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/siemens_reference.jl` only in a trusted checkout with the audited Siemens commit available. The optional test reads four pinned reference files through Git into an isolated temporary directory and imports them in a test module. It compares synthetic 2, 15 and 21 channel acquisitions, verifies MRD signal and geometry, and rejects an invalid RAID table. It does not switch branches or install a different reader. The application retains its bounded stream adapter because the checked reference converter expects file paths.

Use `test/runtests.jl` for the full CPU regression suite and `test/cuda.jl` for the optional direct hardware comparisons. No patient files are required.
