# Compute resources

Open **Server → Compute resources → Configure compute resources** in the controlling tab. Choose settings while the session is idle and press **Apply settings**. All paired tabs see the same policy. Restarting the server restores the defaults.

| Control | Default | Effect |
| --- | --- | --- |
| Device preference | Prefer CUDA | Uses the available CUDA backend for supported operations. Choose **CPU reference** for a repeat run on the host. Device detection can still report a GPU. |
| Julia worker threads | 1 | Select up to eight logical CPUs, limited by the host. New reconstruction processes request one BLAS, MKL and OpenMP thread to avoid nested parallelism. |
| Working buffer limit | Automatic | Reserve 256 MiB of free host RAM. A fixed cap from 256 MiB to 8 GiB can lower the resulting allowance. Existing method limits still apply. |
| Display cache | 16 MiB | Choose Off, 4, 16, 32 or 64 MiB. **Clear display cache** drops cached planes and resets the counters while preserving the current reconstruction. |

## Reading the report

The latest job shows its method, working buffer estimate and status or actual device. Successful workers report elapsed wall time and peak resident host memory when available. Time can include startup, compilation, transfers and a retry. Separate output writers run outside that measurement. Batch processing can include output generation. The peak is sampled with `Sys.maxrss()` inside the returning worker. It excludes other processes and GPU memory.

The estimate depends on the route. It accounts for combinations of source size, samples, channels, trajectory, image grid, copies, maps and workspace. Small practice inputs use fixed allowances. Compiler, allocator, driver and library overhead can be substantial. A buffer cap cannot enforce a process memory ceiling. Avoid competing jobs on a nearly full machine.

If a job exceeds its budget, review the limit and available RAM. Free memory or explicitly choose a smaller supported input. The server preserves the selected resolution and never silently removes channels, echoes or partitions. UTE batches update their estimate after reading each acquisition. Reading the source itself can require additional memory. Joint batches retain their 5 GiB safety limit.

## Device and cache boundaries

Direct, calibration, iterative and echo workers check resources. A CUDA worker failure can trigger one fresh CPU attempt with the same reconstruction parameters. Cancellation and input validation remain separate. A host budget rejection cannot be solved by a device retry. A CUDA result can include host preparation, file I/O, registration, display and export. Comparison uses its own pin limits. This policy does not enable new GPU algorithms or change the MRIReco.jl API.

The server reuses encoded display planes for the direct viewer and linked orthogonal views. Moving one crosshair can reuse the other two planes. The least recently used planes are evicted first. The byte limit covers encoded payloads, with a separate maximum of 64 entries. The cache holds no raw signals, complex volumes or solver maps. Encoded planes still contain image information. They stay in session memory and are discarded on invalidation, settings changes, explicit clearing or shutdown. Clearing the cache leaves results, comparison pins and saved files intact.

## Verify a run

1. Reconstruct the Cartesian phantom with **Prefer CUDA** and check the actual device under **Server**.
2. Change slices and return to a previous slice. Check the cache hit count, then clear the cache and confirm the image remains available.
3. Dismiss the result, choose **CPU reference** and repeat the same reconstruction. Compare results with the same inputs and settings. A cold GPU run can take longer for small arrays.

From the repository root run `julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/compute.jl`. For the optional hardware parity test, set `MRIRECOUI_INTEGRATED=1` and `MRIUI_TEST_CUDA=1` and use `--project=.` with the integrated CUDA environment. The optional Chromium test uses `MRIUI_M21=1` with `node MRIRecoUI/test/browser.cjs` and the existing Playwright setup. All three use synthetic inputs.
