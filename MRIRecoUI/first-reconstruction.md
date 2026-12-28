# MRIRecoUI · Your first reconstruction

**From a local file to a saved image in six steps** · MRIRecoUI 0.1.0 RC1

[Install](#install-and-start) · [Make the example](#make-the-example) · [Six steps](#six-steps-to-an-rss-image) · [Find the files](#find-the-files) · [Compare methods](#reconstruct-the-same-data-three-ways) · [Cartesian MRD](#cartesian-mrd) · [Advanced settings](#advanced-settings) · [Troubleshooting](#troubleshooting)

Start with a two-channel synthetic scan. You will reconstruct a 128 × 128 image and check the saved numerical data. Each red circle points to a control or a status to check. All screenshots use generated data.

![Completed two-channel radial reconstruction in the local MRIRecoUI viewer](guide/viewer.png)

## Install and start

### ① Get the checkout

Install [Julia](https://julialang.org/downloads/) and download or clone the revision of **MRIReco.jl that contains this guide**. Extract the ZIP first if you downloaded one. The project folder must contain both `Project.toml` and `MRIRecoUI/`. The launcher was checked with Julia 1.10.14 and 1.13.5 on Windows.

Open a terminal **in that folder**. Type the following command at the terminal prompt.

```sh
julia --project=.
```

### ② Install the dependencies once

When the prompt changes to `julia>`, paste these two lines. Wait for the prompt to return. Internet access may be needed to download packages.

```julia
using Pkg
Pkg.instantiate()
```

### ③ Open the browser

In the same Julia session, run the following. Keep Julia open while you work.

```julia
using MRIReco
server = MRIRecoUI()
```

The browser opens on this computer. The preferred port is **8080**. If it is busy, Julia selects another available port. Use the tab opened by Julia. Wait for **Connected** and the **Reconstruct your data** heading. For later sessions, start Julia from the same folder and repeat step ③.

> [!TIP]
> If you see a pairing message, run `MRIReco.pairing_url(server)` in the same Julia session. Open the complete one-time link in a new tab. Keep that link private. If a different tab has control, use **Server → Release control** there and **Take control** in your new tab.

The integrated launcher checks for CUDA. Its first GPU setup can require downloads and compilation. You can use a CPU-only session by launching with `server = MRIReco.ui(check_cuda=false)` instead. Check the device reported for the completed run.

## Make the example

Use a **second terminal** in the same project folder. Run this command once.

```sh
julia --project=. MRIRecoUI/examples/quick_ute.jl
```

The [example generator](examples/quick_ute.jl) prints the path to `teaching.dat` in a new folder under your home directory. Keep the files together. No patient download or scanner is needed.

| File | What to do |
| --- | --- |
| `teaching.dat` | Select this synthetic Siemens-style file for the six steps below. |
| `ktraj_data.npz` | Leave it beside the signal. It contains the X and Y sample positions. |
| `teaching.mrd` | Use it for the separate [Cartesian exercise](#cartesian-mrd). |

**Using your own data?** Keep a trusted copy in a writable private folder. Use the Siemens shortcut only for a matching acquisition. For a Cartesian MRD or HDF5 acquisition, skip to [Cartesian MRD](#cartesian-mrd). A single file and an ordered echo train have different workflows.

## Six steps to an RSS image

### ① Choose what to save

In **Reconstruction**, find **Save beside the input**. Leave **Julia (.jld2)** and **PNG previews** checked. They are on by default. Use PNG for a quick look and JLD2 for numerical work. **NumPy** is optional. Clearing all output formats gives a view-only run.

![Step 1. The Julia output checkbox is highlighted. PNG previews are also enabled.](guide/01-output.png)

### ② Select the signal

Click **Select file**. In the system dialog, browse to the generated folder, select **teaching.dat** and click **Open**. Select only the signal. The app looks for the nearby coordinates automatically.

![Step 2. Select file is highlighted on the Reconstruction page.](guide/02-select.png)

The inspector shows a file number and size to keep filenames private. Wait for **Quick reconstruction**. You do not need to save an MRD first.

### ③ Use the recommended settings

Click **Reconstruct with defaults**. Julia checks the selected measurement and reads the nearby ADC coordinate arrays. If this button is missing, follow [Advanced settings](#advanced-settings).

![Step 3. Reconstruct with defaults in the Siemens inspection dialog.](guide/03-defaults.png)

### ④ Confirm the scan

For the generated example, expect measurement **1**, **2 channels**, **128 × 128**, a **140 × 140 mm** field of view and **10 mm** thickness. Click **Validate and reconstruct**.

![Step 4. The confirmation dialog shows the acquisition and the Validate and reconstruct button.](guide/04-confirm.png)

The scanner header supplies geometry, dwell and receiver information. The teaching preset assumes nominal XY coordinates in cycles per meter, samples first and positive polarity. B₀ correction is off. You do not need to enter frequency units. When using a different acquisition, confirm that the trajectory belongs to that acquisition. Matching lengths alone cannot prove this.

### ⑤ Watch the reconstruction

The title changes to **Radial reconstruction**. The example has **1,572 spokes** and **500 samples per spoke**. Wait while Julia prepares the engine and reconstructs both receive channels. The first call may take several minutes. Avoid starting a second job. The progress capture shows a CUDA session. The completed example below uses the CPU reference session, so the device labels differ.

![Step 5. Radial reconstruction is in progress and the engine is loading.](guide/05-run.png)

### ⑥ Check the image and the save confirmation

Look for **RSS magnitude**. Root sum of squares (RSS) combines the channel magnitudes into one image. The phantom should have a bright outer ring and four different circular features. Check **Saved** and note the folder name before leaving the viewer.

![Step 6. Saved identifies the output folder and the RSS method beside the reconstructed image.](guide/06-result.png)

## Find the files

Open the folder that contains **teaching.dat** in your operating system's file manager. Look for the new folder whose name matches **Saved**. The suffix changes on every run. Each reconstruction gets a separate folder.

```text
MRIRecoUI-example-…/
├── teaching.dat
├── ktraj_data.npz
├── teaching.mrd
└── MRIRecoUI-…/
    └── RSS/
        ├── settings.json
        ├── julia/
        │   ├── reconstruction.jld2
        │   └── trajectory.jld2
        └── png/
            └── magnitude/
                └── slice-0001.png
```

Open **slice-0001.png** to see the preview. Read **settings.json** to check the actual device and reconstruction settings. The trajectory companion contains the normalized coordinates used by the radial reconstruction. Preserve the original inputs for replay.

<details>
<summary>Check the numerical data in Julia</summary>

Replace the example path with the folder named in **Saved**, including its final **RSS** subfolder.

```julia
using JLD2
rss = raw"C:\Example\MRIRecoUI-run-ID\RSS"
data = JLD2.load(joinpath(rss, "julia", "reconstruction.jld2"))
size(data["magnitude"])    # (128, 128, 1)
size(data["coil_images"])  # (128, 128, 1, 2)
all(isfinite, data["magnitude"])
```

The final axis of `coil_images` indexes the receive channels. The combined RSS image has no phase. Use the complex coil data for phase inspection. PNGs are display-scaled.

</details>

## Reconstruct the same data three ways

These optional experiments use the same two-channel teaching acquisition. Complete steps ①–⑥ first. Keep output saving enabled. You can return to the RSS viewer at any time by closing the solver dialog.

### RSS · direct reference

① Choose **Reconstruct with defaults**. ② Confirm **Validate and reconstruct**. ③ Wait for **Saved**.

| Reconstructed magnitude | Configuration and result |
| --- | --- |
| <img src="guide/rss.png" width="320" alt="RSS output with a bright perimeter and four interior disks"> | **128 × 128**, two channels, direct density-weighted adjoint NUFFT. Nominal XY trajectory. No iterative penalty, whitening or field map. The saved magnitude matches the root sum of squares of the two complex channel images. |

### CG-SENSE · sensitivity encoding

**① Choose CG-SENSE** under the RSS image. In the map selector, choose **Estimate from coil images**. Leave the solver on CGNR with L2 regularization. If a map source has not been selected, the run button may be disabled.

![CG-SENSE step 1. Receiver sensitivity estimation from the reconstructed channels.](guide/solver-cg-settings.png)

**② Click Run CG-SENSE.** Keep **10** as the maximum number of iterations and **0.001** as the L2 weight for this demonstration.

![CG-SENSE step 2. Run the configured reconstruction.](guide/solver-cg-run.png)

**③ Inspect the reconstruction.** Check the iteration count and stopping reason below the image. Select **Magnitude** or **Phase**. Click **Close CG-SENSE** when ready to try the next method.

![CG-SENSE reconstruction displayed with its solver statistics.](guide/solver-cg-result.png)

| Reconstructed magnitude | Configuration and result |
| --- | --- |
| <img src="guide/cg.png" width="320" alt="Exported CG-SENSE magnitude image"> | **CGNR / L2**, smoothed sensitivity maps, density weighting, measurement-based normalization. Requested weight **0.001**, relative tolerance **1e-5**. **CPU** · 10 iterations · Iteration limit. Effective weight after normalization 3.074e-05. The complex result is saved under `CG-SENSE/julia/reconstruction.jld2`. |

### CS-TV · total variation

**① Choose CS-TV** in the RSS viewer. Use **Estimate from coil images** again. Keep the same data and field settings so the comparison changes only the reconstruction method.

![CS-TV step 1. Sensitivity estimation in the TV solver.](guide/solver-tv-settings.png)

**② Click Run CS-TV.** For this exercise keep **6 ADMM iterations**, **5 CG steps**, **10 TV steps**, **0.002 TV strength** and **ρ = 0.1**. Higher TV strength can reduce fine detail.

![CS-TV step 2. Start the ADMM reconstruction.](guide/solver-tv-run.png)

**③ Inspect the reconstruction.** Wait for **CS-TV ready**. Check the statistics before closing the dialog. The **Compare results** button opens the linked comparison when results are available.

![CS-TV reconstruction in the viewer with its reported parameters.](guide/solver-tv-result.png)

| Reconstructed magnitude | Configuration and result |
| --- | --- |
| <img src="guide/tv.png" width="320" alt="Exported CS-TV magnitude image"> | **ADMM / TV**, smoothed sensitivity maps, density weighting, measurement-based normalization. Requested weight **0.002**, relative and inner tolerances **1e-5**, absolute tolerance **0**. **CPU** · 6 iterations · Iteration limit. Effective weight after normalization 6.148e-05. The complex result is saved under `CS-TV/julia/reconstruction.jld2`. |

### Compare the saved images

| RSS · two channels | CG-SENSE · L2 | CS-TV · total variation |
| :---: | :---: | :---: |
| <img src="guide/rss.png" width="270" alt="RSS"> | <img src="guide/cg.png" width="270" alt="CG-SENSE"> | <img src="guide/tv.png" width="270" alt="CS-TV"> |

Each panel is the actual PNG saved by that method. Each uses its own peak for display. Check that the orientation, ring and disk positions agree. Use the JLD2 data for numerical comparisons. These results verify the workflow on generated data. They do not establish a preferred method for a patient scan.

## Cartesian MRD

For a second exercise, click **Return to reconstruction** after the previous run. Use **Select file** to open `teaching.mrd`. This file contains a 32 × 32 single-channel Cartesian grid with two rectangular landmarks. A supported ISMRMRD acquisition may also end in `.h5` or `.hdf5`. An arbitrary HDF5 file will not work.

### ① Prepare the profiles

Inspect the selected slice, contrast and repetition. Counters start at zero. The example has a **Full Cartesian grid** and one channel. Click **Prepare profiles**. A complete regular grid already defines the positions, so no external trajectory is needed.

![Cartesian step 1. Prepare profiles under the selected acquisition group.](guide/mrd-prepare.png)

### ② Reconstruct the prepared image

Click **Reconstruct selected image**. For a supported multichannel grid the action is **Reconstruct with RSS**. To change groups first, click **Undo preparation**.

![Cartesian step 2. Reconstruct selected image after profile preparation.](guide/mrd-run.png)

### ③ Inspect magnitude and phase

Click **Phase** to inspect the phase of this complex single-channel result. Switch back to **Magnitude** for the preview. Check **Saved**. This run uses a **Direct** directory beside the MRD input, separate from the previous RSS output.

![Cartesian step 3. Phase control in the single-channel viewer.](guide/mrd-phase.png)

| Magnitude | Phase |
| :---: | :---: |
| <img src="guide/cartesian.png" alt="The Cartesian magnitude contains a large gray rectangle and a small white square." width="210"> | <img src="guide/phase.png" alt="Cartesian phase of the synthetic complex phantom." width="210"> |

**Result and configuration** · Direct Cartesian reconstruction on CPU, 32 × 32 samples, one channel, one slice and a 160 × 160 mm field of view. The reconstructed magnitude contains a large gray rectangle and a smaller white square. The example's complex image is in `Direct/julia/reconstruction.jld2`. Phase outside the object has no reliable meaning where the signal is near zero.

## Advanced settings

These steps are optional for the teaching example. Use them to inspect the mapping, change methods or supply the coordinates yourself.

### ① Locate the trajectory

Open `teaching.dat` again and choose **Advanced settings**. If a file contains multiple measurements, choose the imaging measurement and click **Inspect measurement**. Under **2D sampling trajectory**, click the matching **Review source** button. If no file is listed, use **Select trajectory file** and choose the corresponding NPZ, NPY, JLD2, MAT or CSV file.

![Manual step 1. Review the proposed pair of ADC coordinate vectors.](guide/manual-source.png)

### ② Check the mapping

The example uses nominal XY coordinates, **cycles/m**, samples fastest, no axis flips and a 128 × 128 grid. The physical field of view is 140 × 140 mm with 10 mm slice thickness. Use these values only for this example. The two vectors each contain 1,572 × 500 = 786,000 positions.

![Manual step 2. Coordinate source, units, layout and polarity.](guide/manual-units.png)

For a single file, keep **Independent scan**. Verify the sequence, ADC order, units and geometry, tick the confirmation box and click **Validate trajectory**. If any detail is uncertain for your own acquisition, ask the sequence author for the coordinate convention before proceeding.

![Manual step 2 continued. The confirmation checkbox and Validate trajectory button.](guide/manual-check.png)

### ③ Choose a reconstruction method

Review the sampling preview, choose a method and click **Reconstruct radial**. Confirm the selection. For the teaching scan, start with **RSS / Direct**.

![Manual step 3. The method selector and Reconstruct radial action.](guide/manual-method.png)

| Choice | What happens next |
| --- | --- |
| **RSS / Direct** | Reconstructs the reference image and combines channels for a multichannel input. |
| **CG-SENSE** | On compatible multichannel inputs, prepares RSS first and opens the solver settings. Choose **Estimate from coil images** and click **Run CG-SENSE**. |
| **CS-TV** | Prepares RSS first and opens the regularized solver. Check the TV weight and iteration limits before clicking **Run CS-TV**. |

Leave field correction off for this example. **Hz** and **rad/s** describe off-resonance frequency. They are different from trajectory units such as **cycles/m**. Open [the field guide](test/field-validation.md) before using a measured map.

## Troubleshooting

| What you see | What to do |
| --- | --- |
| `MRIRecoUI` is undefined | Quit Julia. Reopen the checkout containing this guide, run `julia --project=.` there and repeat the setup. |
| **Quick reconstruction** is missing | Check that the signal and matching coordinate file are in the same folder. The shortcut requires a unique match and compatible UTE metadata. Use the manual workflow if needed. |
| **Save as MRD** asks for extra metadata | Conversion and direct reconstruction are separate actions. For this example, choose **Reconstruct radial**. Never invent a missing frequency to enable conversion. |
| The first reconstruction seems slow | Look at the current stage. Julia may be compiling. The actual device is reported after the run. |
| The image is visible but there is no output folder | Check that a format was selected before the run. Wait for **Saved**. On a write failure, check disk space and write permissions. Synthetic guided practice runs stay in memory. |
| Several scans belong to one echo train | Choose **Select folder** and follow the [echo series guide](echo-series.md). Verify TE order and units before combining images. |
| You have a volume or an array without a scanner header | Start with [3D import](volume-import.md) or [raw k-space](kspace.md). Do not flatten a volume into a 2D acquisition. |

## Finish the session

Wait for pending writes, then use **Server → Stop server → End session**. To keep working later, retain the original signal, sidecars and [project recipe](projects.md). Keep real acquisitions, derived images, private paths and pairing links out of public repositories.

_Capture notes · These screens were recorded in Chromium using the browser test harness. It supplied the generated files in place of the native file chooser. The numbered callouts were added for this guide._

[Back to MRIRecoUI](README.md) · [Trajectory reference](trajectories.md) · [Output formats](workspace.md) · [Compute settings](compute.md)
