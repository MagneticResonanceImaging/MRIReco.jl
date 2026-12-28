# Private 3D projects and output

## Save a volume

1. In **Reconstruction**, select a file and review the acquisition group and trajectory. Set **Save beside the input** before running. Clear all output formats and leave DICOM and the MRD copy off for view-only use.
2. Choose Julia for full-precision complex data, NumPy for NPY and NPZ, or PNG for magnitude previews. To keep the full MRD beside a volume, explicitly enable the one-run MRD copy after selecting an MRD or numeric input. This can duplicate identifying metadata and unrelated groups. For Siemens use **Save as MRD** in the inspector, which checks conversion prerequisites separately.
3. For a single volume, request derived DICOM only with verified LPS orientation, first voxel position, sequence and signed slice step. The absolute step and thickness must equal the reconstructed FOV divided by depth. The exporter checks in-plane spacing, slice positions, tags and quantized pixels. A missing step or inconsistent spacing prevents publication. Use JLD2 or NumPy for multi-echo volumes. A 4D echo axis cannot be exported as a stack of slices.
4. Reconstruct the volume and wait for **Saved**. Each advanced solve creates a separate run when saving is enabled. If an export fails the preview remains available. Check the geometry, write permissions and free disk space. Practice simulations support project capture without automatic image export.

The writer stages a unique folder beside the original signal and publishes it by directory rename. For numeric inputs the prepared MRD is temporary unless the optional copy is requested. No destination paths come from project JSON.

```text
MRIRecoUI-<run>-<random>/<method>/
  settings.json
  recipe/project.json
  recipe/replay.jl
  volumes/volumes.jld2
  volumes/volumes.npz
  volumes/*.npy
  maps/maps.jld2
  maps/maps.npz
  maps/sensitivity.npy
  previews/echo-01/slice-0001.png
  dicom/image-0001.dcm
  dicom.zip
  mrd/acquisition.mrd
```

Only requested formats and applicable arrays appear. Magnitude is Float32. Complex images, coil images and sensitivities are ComplexF32. Image axes are X, Y, Z and optionally echo in ascending TE order. Coil and map arrays use channel last. RSS stores magnitude and the original direct coil data when available. Previews share one peak over all echoes. Preview values are unsuitable for quantitative reuse.

## Replay in a fresh session

Use **Projects → Capture latest run → Save project** or open the saved recipe directly. Reconnect each alias to the original file using **Projects → Open project**. SHA-256 fingerprints are verified before replay. The optional copy is a substitute only for a byte-identical MRD input. Numeric projects require their original arrays. A spatial B0 CSV must be supplied separately. Review the settings before choosing **Replay project**. Saving on replay is opt-in and creates a new JLD2 run.

Keep the generated `recipe/replay.jl` beside its original `project.json`. Edit the input aliases in the script to point to your local files. The script checks the JSON digest before replay.

Version 3 adds engine identity and route review to the version 2 volume format. Both record the encoding family, group, measurement and selection, zero filling, grid, FOV, input mappings, units, Julia and engine versions and observed device. Advanced recipes retain the calibration controls, density, solver, correction settings, echo correspondence and temporal coupling. The replay checks the prepared group and geometry and uses the current CUDA capability with CPU fallback. Results can vary slightly across devices. Versions 1 and 2 remain readable with version-only engine checks. See [project controls and handoffs](projects.md) for the redacted report, Julia script and notebook. The report omits fingerprints, paths and images. Review all technical parameters before sharing.

```julia
using MRIReco
image = MRIReco.replay_project("project.json", ["input1.mrd"]; save=false)
```

Single-volume direct multichannel replay retains the existing packed viewer stack. Use the saved volume and coil arrays for explicit axes. Advanced multi-echo replay returns an X × Y × Z × echo array. No relaxation analysis is performed.

## Verification

Run `julia --project=MRIRecoUI MRIRecoUI/test/volume_projects.jl` and `julia --project=MRIRecoUI MRIRecoUI/test/volume_project_sources.jl` from the repository root. Set `MRIUI_TEST_CUDA=1` for automatic GPU detection on the original MRD run. The fresh replay deliberately exercises CPU compatibility. The Chromium project test uses `MRIUI_WORKSPACE=1`, `MRIUI_MPR=1`, `MRIUI_PROJECTS=1` and `MRIUI_V10=1` with the browser setup in the README.
