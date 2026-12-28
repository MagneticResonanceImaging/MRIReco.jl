# Reproducible reconstruction projects

New captures use schema 3 for both [volumes](volume-projects.md) and 2D work. Older version 1 projects and version 2 volumes open directly. Reconstruct and capture again to record the current installation. Opening an older file leaves its original provenance intact.

## Review before replay

Check the recorded route and device under **Projects**. The server compares Julia and MRIReco versions, a SHA-256 digest of the engine source and plan files, the RecoPlan API and the available presets. If any differ, verify the aliases, read the changes and check the review box before replay. A new binding or project resets the checkbox. Julia scripts stop on these differences. Open the JSON in the browser for review. Older projects only support version comparisons.

The digest identifies source files. It cannot verify authorship, package dependencies, GPU drivers or numerical equivalence. Use trusted private files. The saved device and route describe the previous run. MRIRecoUI resolves the method again on the current machine, tries CUDA first when enabled and supported, and records CPU fallback when a GPU attempt fails.

### How to interpret routes

- **Direct** covers direct reconstruction and RSS. CPU uses the direct preset when supported, with the dictionary interface on older engines. Acquired 2D non-Cartesian data can require the density-checked adjoint. CUDA uses MRIReco operators. RSS combines channel magnitudes by the square root of the sum of squares.
- **CG-SENSE and CS-TV** use the multiCoil preset where compatible. Operator and zero-tolerance adapters retain solver controls and stopping behavior. See [iterative plans](iterative-plans.md) for regularization, tolerances and exceptions. Field correction requires compatible sampling times and a registered field map.
- **Volume echoes** can use multiCoilMultiEcho for fully sampled Cartesian joint reconstruction. Masks and non-Cartesian trajectories require per-echo encoding. See [echo coupling](volume-echo.md) for TE order and weighting.
- **Batch** identifies repeated reconstructions with the saved scale mode. The recorded route never selects executable code. [Engine checks](engine.md) describe how workers verify the installation.

## Repeat a run in a new session

1. Complete a reconstruction and wait for any output writers to finish. Open **Projects** in the header. Check the source and method under **Latest run**.
2. Choose **Capture latest run**. Keep the source files in place while the server fingerprints them. Expand **Review recorded parameters**, then choose **Save project**. Keep `MRIReco-project.json` with the private research records.
3. Start a fresh session with `using MRIReco` and `MRIRecoUI()`. Choose **Projects → Open project** and select the JSON file. Opening a project only validates settings.
4. Select each input in alias order. Use the original signal, trajectory and field files where requested. They can be renamed or moved. Preserve the original bytes and the common signal folder for a series. Keep suffixes for headerless raw inputs. See [content detection](input-probes.md). A single shared trajectory needs one binding. A mismatch or cancellation leaves the alias unverified.
5. Review the grid, channels, method, corrections and echo order. **Replay project** replaces the current work in the viewer. Verify every alias and acknowledge any engine changes first. The server rechecks the files before starting. Close the dialog after completion to inspect the image or echo series.
6. For file-backed data, select **Save a private JLD2 result** before replay to create new output beside the signal. The default is view only. DICOM, PNG and other previous export choices are never enabled by the project. **Clear project** discards the opened document and bindings in this session. It leaves downloaded files and the original run on disk.

## Julia and notebook handoff

Download **Julia script** or **Julia notebook** together with the JSON. Edit the placeholder paths in a private copy. For the script, keep the project beside the script. For IJulia, select a kernel with the indicated package installed and start in the project directory. The notebook has no saved outputs. Both downloads use the same generated Julia code. The script and notebook verify the exact bytes of the accompanying JSON before calling replay_project. Keep the downloaded filename and avoid reformatting the JSON. If you mix downloads, export the pair again.

```julia
using MRIReco
result = MRIReco.replay_project("MRIReco-project.json", ["signal.mrd"];
                                save=false, check_cuda=true)
```

Pass an empty path list for a built-in example. A standalone development session uses `using MRIRecoUI` and `MRIRecoUI.replay_project` instead. Replay starts a temporary loopback session and closes it on completion or error. Direct reconstruction returns the complex image or channel stack. Iterative reconstruction returns the reconstructed volume. An echo batch returns the job record including previews and scaling. Use `save=true` for full private echo outputs.

## Recorded settings

- Synthetic [Sampling lab](sampling-lab.md) experiments retain their pattern, reduction factor, noise level and seed.
- Julia and engine versions, original execution device, source, method, reconstruction grid, channel count and selected acquisition group or Siemens measurement.
- For supported standalone arrays, the preparation options include axis assignments, dimensions, physical units and dataset selections. Non-Cartesian inputs retain the trajectory mapping or reuse the coordinates embedded in MRD. A Siemens sidecar is a separate trajectory input.
- Single-plane projects retain the tested solver and penalty pair, sample weighting and normalization. Earlier recipes default to density weighting and measurement-based scaling. Iterative settings include the calibration method, channel count, whitening choice, regularization, iteration limits, tolerances and applicable B0 settings. External field CSV values stay in the original file. A uniform field is a scalar setting. For [calibrated UTE trains](echo-maps.md), keep each .sens.csv or .field.csv beside the appropriate acquisition. Replay verifies ordered sidecar digests, including the complete CSV bytes.
- Ordered UTE rows reference signal and trajectory aliases, measurement and TE in milliseconds. Replay retains optional registration and the scale mode. Joint projects also store the temporal basis, ordered bins or rank, coupling and relative tolerance. Recorded gains are references. Replay recomputes them from the reconstructed series. Older records without a basis use the full echo basis.

Replay uses the installed reconstruction engine and current CUDA availability. Versions and original device are provenance. This document does not lock the environment. Retain the Julia environment and package revision separately for strict comparisons. Compare images numerically with an appropriate tolerance, since FFT and GPU rounding may vary.

## Privacy and compatibility

The server accepts a bounded JSON schema up to 192 KiB. It rejects unknown versions and fields, executable settings and paths. Only the controlling browser receives the recipe. Input records contain aliases, roles, extensions and SHA-256 fingerprints. The field CSV fingerprint ignores surrounding whitespace. A fingerprint can link repeated use of a file. Treat the project as private. **Redacted report** omits fingerprints, paths, images and input names. Review technical parameters before sharing any report.

The project contains settings only. Preserve original inputs separately. A file with changed contents must be captured again. Imported practice coil maps, non-Cartesian legacy C64 arrays, unsupported dataset selectors and inspection-only sources cannot be captured. A failed capture does not invalidate the original reconstruction. If replay fails, check the selected acquisition, memory, package versions and input mappings.

## Verification

Run `julia --project=MRIRecoUI MRIRecoUI/test/projects.jl` from the repository root. The test generates a synthetic MRD, rejects invalid projects and modified files, reopens a relocated input, compares the complex result against its reference and checks private JLD2 output. For the browser test, set `MRIUI_WORKSPACE=1` and `MRIUI_PROJECTS=1` and run `node MRIRecoUI/test/browser.cjs` with Playwright Core and Chrome available. The browser test replaces the native chooser with a synthetic file selection.

### Local validation record

The M17 suite passed 22 checks on each of Julia 1.10.14 and 1.13.5, including ordered echoes and trajectory reuse. Chrome completed an MRD capture, four downloads, reset, reimport, rebinding and replay without external requests. Additional synthetic CPU checks covered a two-echo Siemens batch with shared scaling and an integrated spiral NPY replay with CG-SENSE. The maximum absolute complex difference between the original and replayed phantom was 2.40274e-7 against a 2e-6 tolerance. These checks do not establish GPU parity or validation with patient acquisitions.
