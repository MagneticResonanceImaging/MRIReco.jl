# CUDA and root-sum-of-squares reconstruction

Start the integrated application with the usual Julia command.

```julia
using MRIReco
server = MRIReco.ui(port=8080)
```

1. Check the CUDA status in the footer. The app detects the device automatically. The server panel also lists loadable MRIReco presets.
2. Choose a file, confirm the acquisition group and review the number of recorded signal columns. For 3D radial data, verify the [trajectory and volume](radial3d.md) first.
3. Reconstruct and check the backend shown for this run. An available device is preferred. CPU execution remains available if CUDA is missing. The direct worker can retry in a fresh CPU process after a GPU failure. For a CPU reference, start the session with `check_cuda=false`.
4. With multiple receivers, inspect **RSS**, then select a receiver and compare **Magnitude** and **Phase** at the same position. A single receiver keeps its complex image. RSS is a nonnegative magnitude and has no phase. No sensitivity maps or coil compression are required.

For a repeatable exercise, open **Guided practice → 3D radial lab**, select **Center out**, choose 1,024 spokes and four channels, then reconstruct. Inspect the linked planes. The 3D radial result remains a preview. Saving a project, automatic export and DICOM output are disabled for this mode.

## Channel and device behavior

The common input layout is `x × y × z × contrast × channel × repetition`. RSS computes the square root of the sum of squared magnitudes along dimension five. Contrasts and repetitions remain independent. The viewer accepts one group at a time. It receives one contiguous stack for RSS followed by the complex receiver stacks in recorded order.

On the CPU, MRIRecoUI calls `MRICoilSensitivities.mergeChannels` on six-dimensional arrays. On CUDA, the equivalent `sqrt.(sum(abs2, images; dims=5))` avoids allocating a power image for every channel. A reserved region in the output receives RSS after the adjoint. For direct images, the worker transfers the combined stack to the host once for display. The calibration and field-corrected paths have separate working buffers.

|Direct acquisition|Signal upload|Density and image operations|
|---|---|---|
|Cartesian plane or 2D slice stack|All channels together per slice|One constant scaling factor, device adjoint and RSS|
|Cartesian 3D|All channels together per volume|Device adjoint and RSS across channels at each voxel|
|Radial or UTE 2D|All channels together per selected group|Device density compensation, device adjoint, circular shutter when specified and RSS|
|Radial 3D|One signal matrix plus one weight vector|Validated shell weights from the host, device adjoint without a shutter and device RSS|

The table counts explicit signal and weight copies in the UI. MRIReco, CUDA and FFT libraries can transfer planning metadata and perform scalar synchronization. A simulated volume uploads a separate source per channel for forward encoding. Input decoding, geometry checks and viewer packing still involve the CPU.

## 3D compatibility

The private volume worker delegates encoding to `MRIReco.encodingOps_simple` with oversampling 2 and kernel size 3. The bundled direct preset cannot express these settings with the validated shell density and device-resident channel output. The adapter accepts either full density or square-root density with an explicit convention. It squares the latter exactly once. Each sample needs a finite positive weight. The same operator and full density are reused across channels.

The worker checks the 1 GiB working estimate and available GPU memory before constructing the volume operator. A memory refusal does not change the grid, precision, sampling or channel count. The validated radial path requires normalized 3D coordinates, ComplexF32 data, one contrast, one repetition and a single volumetric group. It does not accept spiral trajectories as radial spokes. This adapter does not enable new acquisition families.

## Reproducing the checks

From the repository root, run the following commands with the appropriate projects instantiated.

```sh
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/channel_images.jl
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/cuda.jl
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/cuda_fallback.jl
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/device_benchmark.jl
```

Set `MRIUI_R03_CUDA=1` and run `julia --startup-file=no --project=. MRIRecoUI/test/channel_images.jl --integrated` to require CUDA with the integrated engine. Set `MRIUI_TEST_CUDA=1` and run `julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/radial3d.jl` for the independent 3D DFT and GPU comparisons. The fallback test deliberately hides the GPU in a child process.

The benchmark reports the first execution separately, warms the operation again and measures ten synchronized repetitions. The median is the average of the two middle times. The nearest-rank p95 is the largest of ten samples. Allocation totals are cumulative per run. The optional pool high-water mark includes live allocations in the Julia CUDA pool and excludes non-pool driver memory. Compare identical fixtures on an idle machine. All distributed test fixtures are synthetic.
