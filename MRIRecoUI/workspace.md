# Opening research data and saving results

This fork includes MRIRecoUI. Follow [Start](README.md#start) to launch it from Julia or the terminal. The terminal process serves only the local machine and opens a browser. A working desktop session is needed for the system picker. Windows uses PowerShell and Windows Forms to bring the system dialog to the foreground, macOS uses osascript and Linux uses zenity. For a headless computer or a missing picker, pass a dedicated input folder at launch and use the MRD or Siemens card.

## Start with real data

1. Choose **Reconstruction**. Review **Save beside the input** first. Julia and PNG are checked by default. Clear all three formats and leave [DICOM](dicom.md) disabled to view without saving. For DICOM, select the input before confirming geometry. Use an authorized writable location outside version control. Output can contain identifiable anatomy.
2. Choose **Select file** and select a .dat, .mrd, .h5 or .hdf5. The system dialog runs where Julia is running. A single selected acquisition opens its inspector automatically. Windows also supports multiple selections in the same directory. Use **Cancel selection** if the dialog is inaccessible.
3. For a series, choose **Select folder**. Julia checks immediate children, up to 100 supported acquisitions. The numbered aliases remain stable when you choose **Up** or **Down**. Compare sizes and acquisition details against your scan log. Select **Open** for each acquisition in turn. The saved sequence position reflects your order at reconstruction time. For Siemens UTE, use [Multi-echo UTE](echo-series.md) to review TE values, set positions and apply one gain to the whole series.
4. Review the measurement, acquired channels, samples and encoding. For a Siemens radial measurement, choose [Select trajectory file](trajectories.md) to load MAT, NPZ, NPY, JLD2 or CSV. Use **Validate trajectory** and inspect the plot before confirming reconstruction. Follow the [Siemens instructions](README.md#inspect-a-local-siemens-dat) for conversion and the CSV contract. For Cartesian Siemens data, convert a supported measurement to MRD and open the saved MRD.
5. For MRD, prepare the required group. A fully sampled regular Cartesian grid uses acquisition indices. Radial MRD must contain validated coordinates. Nonuniform readout needs its actual sampling positions or verified prior regridding. Density compensation alone does not establish those positions.
6. Review the execution device and the save status. Wait for **Saved**. On failure, check write permissions and free space. The image remains in the viewer. Use a new selection to refresh a scoped list. Source names and absolute paths remain local to Julia and the operating system picker. All paired tabs can see technical details.

## Explicit arrays and specialist pairs

For MAT, NPY, NPZ, JLD2 and CSV, see [standalone k-space](kspace.md). Use **Select file** for one signal array.

The binary pairs below use little-endian Float32 pairs (real, imaginary) for one 2D acquisition. Enter the physical FOV X and Y, slice extent in mm, dwell time in microseconds and resonance frequency in Hz. Verify every value against the scanner or sequence. The temporary MRD leaves unknown patient directions unset.

| Select | Interpretation |
| --- | --- |
| `scan.c64` Cartesian | Select the actual fastest-to-slowest permutation of Sample, Profile and Channel. A Julia array shaped (samples, profiles, channels) uses that order. A C-contiguous array with the same shape uses Channel, Profile, Sample. Centered full grid only. |
| `scan.c64` radial | Supply `scan.nodes.f32` with Float32 X then Y for every sample of each profile in cycles/pixel. Enter output matrix X and Y. Axis controls apply to signal only. |
| `scan.cfl` | Matching `scan.hdr` with BART dimensions X, Y, 1, channel and singleton trailing dimensions. Cartesian only. |
| `scan.df` | Matching `scan.traj` using the MRIFiles DF layout. Four Int32 header fields precede each payload. One channel and one radial slice with normalized XY coordinates. |
| Bruker directory | Select a folder with fid, acqp and method. Open an eligible Cartesian FLASH row to prepare a temporary MRD. Other layouts, including rawdata.job0, are inspection only. |

Native GE and Philips import is unavailable. Use a verified MRD acquisition. Use [external trajectories](trajectories.md) in the Siemens inspector. Raw .c64 inputs still use the binary node pair. The reader checks file lengths, finite samples, explicit axes and geometry before opening a temporary MRD. Limits include 64 channels, one million sample/profile pairs, eight million complex elements and matrix dimensions from 8 to 1024. Additional MRD and reconstruction limits apply.

## Output tree

Each completed file reconstruction gets its own directory beside the original selection. For example, an RSS result with all formats enabled yields

```text
MRIRecoUI-<run>-<random>/
  RSS/
    settings.json
    julia/reconstruction.jld2
    png/magnitude/slice-0001.png
    numpy/magnitude/image.npy
    numpy/complex/coil_images.npy
```

The writer stages the files together and publishes a new directory without overwriting earlier runs. Synthetic practice stays in memory. Supported method directories include Direct, RSS, Corrected-RSS, CG-SENSE and CS-TV. Settings describe the method, actual device, acquisition and applicable solver parameters. Preserve the source measurement, external maps and trajectory separately for reproducibility.

```julia
using JLD2
result = JLD2.load(joinpath(run_directory, "RSS", "julia", "reconstruction.jld2"))
magnitude = result["magnitude"]       # X, Y, slice
coils = result["coil_images"]        # X, Y, slice, channel
settings = result["settings_json"]
```

JLD2 is a Julia package format for structured numerical data. The complex image is stored as `image` when available. RSS has no combined phase. Original RSS coil images retain complex values. PNG previews use an eight-bit display scale per run. Never use them for quantitative fitting. NumPy output is optional for interoperability. Complex reconstructions also provide phase and real previews, and optional imaginary and complex NumPy arrays.

## Validation

Run `julia --project=MRIRecoUI MRIRecoUI/test/workspace.jl` for synthetic reader, selection and writer tests. Run the full suite with `julia --project=MRIRecoUI MRIRecoUI/test/runtests.jl`. For the optional Chromium test set `MRIUI_WORKSPACE=1` and use the existing browser test setup. It substitutes a deterministic picker process for the OS dialog and exercises folder ordering, explicit array settings, MRD preparation and Siemens selection. Verify the native dialog separately on each target desktop.

### Review Siemens trajectories

Use the [trajectory review guide](trajectories.md) to map numeric arrays, compare the first profile with the ADC signal, and review a folder in acquisition order. Review history is local to the active selection. The series table uses file numbers and measurement counters to avoid displaying private names.

## Single-plane Bruker FLASH

Choose **Select folder** for a ParaVision directory. A compatible scan adds a Bruker row. Choose **Open**, verify the physical field of view, slice thickness, dwell and frequency, then prepare the temporary MRD and use the Cartesian viewer. Matrix dimensions and recorded channels are locked to the inspected header.

The adapter accepts a full two-dimensional FLASH grid, one slice, echo and repetition, one phase per block, little-endian signed 32-bit complex samples and standard 1024-byte block padding. It checks both parameter files, sample count, receiver count and the complete centered phase permutation before placing the profiles. The original folder is read only. Temporary MRD geometry does not certify scanner orientation. Unknown sequences, repeated or missing lines, partial Fourier, rawdata.job0 and other encodings require an independently verified MRD. Coverage is based on generated fixtures. No real Bruker scanner validation is claimed.
