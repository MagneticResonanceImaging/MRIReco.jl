# 3D release checks and operating limits

## Browser recovery

The linked viewer restores the same crosshair, channel, echo, display mode, window, level and zoom after a reload or a temporary WebSocket interruption. Julia keeps the result in memory. Reconnecting does not submit a reconstruction. Recovery requires the same server, run ID and solver revision. If another paired tab replaced the result, return to the current reconstruction. Use [a private project](volume-projects.md) after Julia exits.

During a brief interruption, wait for **Connected**. The browser makes five automatic retry attempts. If the session expires, request a fresh single-use link from the running Julia session. A new pairing starts without previous viewing coordinates. Image data and input paths are excluded from the small numeric viewer checkpoint in tab session storage. The checkpoint is consumed on reload. A terminal stop clears the saved credential and removes the result interface. Treat paired tabs as trusted viewers. Read-only tabs can see images.

## Keyboard and narrow screens

Use Tab to reach each plane. The highlighted outline shows which plane has focus. Arrow keys move within the plane. Page Up and Page Down move through slices. Hold Shift for steps of five. Each slice slider exposes its axis, current index and total count. The voxel readout reports the current position and intensity. Use **Go to voxel** for exact indices. On small screens the planes stack vertically. The layout supports reduced motion. Browser checks cover keyboard interaction and a 390-pixel viewport. In the final Chromium run, five keyboard moves took 15 ms median (9–46 ms) from Playwright input to the updated readout. No screen-reader certification is claimed.

## Compatibility tested

| Input or operation | Evidence | Boundary |
| --- | --- | --- |
| Cartesian 3D | Complex reference, CPU and CUDA, 64³ through 256³ | Synthetic full sampling, one channel for timing |
| Radial 3D | Full and center-out DFT checks, four-channel CPU/CUDA RSS, browser practice | Synthetic spherical spokes |
| Spiral 3D | Stacks, cones and XYZ windings compared with explicit DFT, browser practice | Synthetic acquisitions |
| Numeric XYZ ingestion | All 25 signal/trajectory pairs across NPY, NPZ, numeric MATLAB v5, JLD2 and indexed CSV | Packed coordinates or indexed columns, checked against normalized MRD samples and nodes |
| MRD and Siemens | Volume group and readback tests, 2D Pulseq routing regression | Scanner-specific evidence still required for geometry and timing |
| Advanced volumes | CG-SENSE, CS-TV, B0, compression and coupled echo regression | Matched synthetic tests, including unequal sample counts |


An accepted file format does not establish coordinate units, polarity, physical orientation or TE. Confirm unresolved choices. A real 3D radial, spiral or multi-echo scanner reference was unavailable. The checks do not establish diagnostic image quality.

## Performance measurements

Windows, AMD Ryzen 7 5700X, GeForce RTX 4060 with 8 GiB, Julia 1.13.5, CUDA.jl 6.6.0 and MRIReco 0.9.2. Each cell gives the median and range of five warm wall times in milliseconds. Device runs include synchronization and result transfer to the host. Reconstruction excludes preparation, preview rendering, file import, worker startup and export.

| Cartesian grid | Prepare | CUDA direct | CPU direct | Three planes and JSON | CUDA pool peak |
| --- | --- | --- | --- | --- | --- |
| 64³ | 1.99 (1.92–2.03) | 5.13 (4.77–5.59) | 6.65 (6.60–6.69) | 0.196 (0.186–0.226) | 8 MiB |
| 128³ | 16.45 (16.23–20.40) | 42.48 (41.35–43.56) | 57.37 (54.73–79.15) | 0.623 (0.617–0.724) | 64 MiB |
| 256³ | 143.10 (137.10–145.01) | 73.17 (71.57–78.03) | 591.14 (533.27–775.71) | 3.19 (2.96–4.38) | 512 MiB |

The first 64³ CUDA call took 34.27 s, including 33.45 s of reported Julia compilation. The first CPU call took 2.58 s, including 2.32 s of compilation. Larger sizes reused compiled methods. The UI uses isolated workers, so repeated browser jobs can still pay compilation costs. Warm in-process times are not end-to-end latency predictions.

The four-channel 64³ radial lesson with 1,024 spokes includes simulation, adjoint and RSS. CUDA took 134.04 ms (132.54–381.46) and CPU took 183.38 ms (176.57–195.80). The CUDA pool peaked at 335.5 MiB. Maximum process resident memory over the benchmark was 3.71 GiB. The pool counter excludes driver and other process allocations. The in-memory benchmark writes no reconstruction files. The small cross-format fixtures and 25 temporary MRDs occupied 275,256 bytes before automatic cleanup. Real output size varies with matrix, channel and echo counts.

The maximum relative complex difference between Cartesian CPU and GPU was 2.40 × 10⁻⁷. Radial difference was 4.55 × 10⁻⁶. The small 3D NUFFT forward error against DFT was 1.49 × 10⁻⁴ and the adjoint inner-product error was 7.80 × 10⁻⁷.

## Failure handling

Advanced volume workers check free host memory for input and output arrays and the planned solver buffers before CPU fallback. CUDA has a separate free-memory check. Estimates cannot guarantee that another process will leave memory available. A failed GPU attempt retries on CPU with unchanged acquisition and controls when resources permit. The reported device identifies fallback. Cancel invalidates the run, terminates the worker and rejects late results. Five warm cancellations of newly started radial jobs took 10.19 ms median (9.91–11.79) from cancellation to process exit. This measures early cancellation, not a worst-case GPU kernel or browser round trip.

## Repeat locally

From the repository root, use a configured MRIRecoUI environment.

```sh
julia --project=MRIRecoUI MRIRecoUI/test/volume_compatibility.jl
julia --project=MRIRecoUI MRIRecoUI/test/volume_resilience.jl
julia --project=MRIRecoUI MRIRecoUI/test/cuda_fallback.jl
julia --project=MRIRecoUI MRIRecoUI/test/volume_benchmark.jl
```

The benchmark requires a working CUDA environment. A missing pool counter is reported as zero. For the Chromium harness, enable MRIUI_WORKSPACE=1 and run MRIUI_MPR=1, MRIUI_G3R=1 and MRIUI_G3S=1 separately. Add MRIUI_V08=1 and MRIUI_V09=1 to the MPR configuration for the joint echo case. See the [3D project checks](volume-projects.md) for the independent project replay run. The harness rejects requests to other origins.
