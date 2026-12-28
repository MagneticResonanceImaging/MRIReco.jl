# MRIRecoUI · Cartesian, radial and UTE reconstruction

[Follow the six-step k-space tutorial](standalone-tutorial.md) to reconstruct Cartesian, radial and spiral arrays in Julia and in the browser. The examples generate their own inputs.

**Siemens reader selection**. In Reconstruction, choose **MRITwixTools (recommended)** or **Native VD/VE (compatibility)** before **Select file** or **Select folder**. The selection applies to the next input. To change readers for the current scan, select the input again. A read failure is reported without silently switching readers. The reader supplies complex samples. The Siemens adapter checks channel order and geometry and writes MRD. Non-Cartesian data still require verified coordinates in ADC order. The UI includes a compatibility bridge for MRIFiles installations without the Twix adapter.

**[Start here · Your first reconstruction in six steps](first-reconstruction.md)** — Install the UI, create a synthetic scan, follow the numbered screenshots and find the saved image.

Run MRIReco.jl from a local browser and inspect your first magnitude image. The **Reconstruction** workspace opens first. Choose **Reconstruct my MRD** for local Cartesian, radial or spiral MRD files. Choose **Inspect Siemens .dat** to reconstruct a radial measurement directly or create an MRD. **Guided practice** opens a separate layout with the five-step Bonito.jl lesson, Cartesian phantom and coil exercises. Use **Open practice** when the sidebar is closed.

**Start with a real scan** using the [Siemens UTE walkthrough](guided-reconstruction.md). For an ordered train, see [shared sensitivity maps and B₀](echo-maps.md). Read the [release and upgrade notes](release.md) before updating.

**Import your data** with [content detection and mixed-format trajectories](input-probes.md).

**Manage reconstruction resources** under **Server**. See [GPU preference, CPU reference, memory limits and the display cache](compute.md).

**Check the active reconstruction engine** in **Server**. See [engine identity and compatibility](engine.md) for the launcher and worker checks.

**Check reconstruction inputs** with the [shared acquisition and result contract](reconstruction-contract.md).

**Reconstruct on CPU** with the [bundled direct preset](reconstruction-contract.md#direct-cpu-reconstruction). No plan file or additional setup is required.

**Use a GPU and inspect individual channels** with [CUDA and root-sum-of-squares reconstruction](gpu-rss.md). The default launcher checks for CUDA automatically.

**Review detected axes and units** with [automatic and manual mapping](axis-inference.md).

**Check [3D compatibility and measured performance](volume-validation.md)** before starting a large run. See the [viewer controls](multiplanar.md) for keyboard navigation and recovery after a connection interruption.

**Save and replay [private 3D projects](volume-projects.md)** with verified input aliases, complex volumes, maps, per-echo previews and geometry-checked DICOM.

**Reconstruct [3D echo series](volume-echo.md)** from compatible contrasts in one multichannel MRD. Review the contrast order by TE and compare independent and joint CG-SENSE with one display scale. The [echo guide](volume-echo.md#choosing-a-reconstruction) explains how the temporal penalty can change relative amplitudes.

**Use [advanced 3D reconstruction](advanced-3d.md)** after a multichannel volume run. Review maps, compress coils, prewhiten with matching MRD noise and compare RSS, CG-SENSE or CS-TV with optional B0 correction. The **3D viewer demo** under **Guided practice** uses a synthetic reference.

**Reconstruct Siemens volumes** with [group selection, partial Cartesian preview and verified XYZ nodes](siemens-volume.md).

**Reconstruct 3D spiral data** from MRD or numeric arrays and explore the [stack and cones lab](spiral3d.md).

**Reconstruct 3D radial data** or try the [3D radial lab](radial3d.md) with full and center-out spokes.

**Review 3D sampling** with [MRD, XYZ arrays and encoded stacks](volume-import.md).

**Inspect a volume** in the [linked three-plane viewer](multiplanar.md). Try the synthetic marker or open a reconstructed Cartesian volume.

For developers, see the [volumetric acquisition contracts and CPU reference](volume3d.md).

**Explore synthetic sampling** in the [Sampling lab](sampling-lab.md) with Cartesian masks, radial spokes, spiral interleaves and seeded noise.

**Repeat a reconstruction** with [Projects, Julia scripts and notebooks](projects.md). Schema 3 records engine changes for review and checks the matching JSON before script replay.

**Reconstructing a batch?** See [Independent UTE batches, joint CG-SENSE and shared scaling](echo-series.md).

**Working with your own files?** Choose **Select file** or **Select folder**. Review the [input formats, trajectory requirements and output tree](workspace.md) before saving results. Select a fully sampled 2D or 3D Cartesian group or a supported 2D radial series. For multiple recorded channels, the viewer opens the combined RSS image and lets you inspect each channel separately.

## Start

### First run

Install this fork once with `using Pkg` and `Pkg.develop(path=pwd())` from its root. In a Julia REPL using that environment, run

```julia
using MRIReco
MRIRecoUI()
```

This opens the browser, checks for CUDA automatically and returns control to Julia. Keep the REPL running. There is no separate UI installation. The root package resolves the browser and file dependencies at install time. It loads the browser module only on demand. Importing MRIReco alone starts no server and installs no GPU packages.

To keep a handle, use the following instead of launching a second server.

```julia
using MRIReco
server = MRIReco.ui(port=8080)
MRIReco.ui_status(server)
# MRIReco.pairing_url(server)  # Generate a private single-use link when needed
# close(server)                # Stop this session
```

Pass `input_root` for an initial folder, `open_browser=false` for manual pairing, or `check_cuda=false` to use CPU only. In a noninteractive script, call `wait(server)` to keep the process alive. Both Julia entry points use port 8080 by default. If occupied, the server chooses another free port. Use the address returned by the running session. A new launch creates another session.

### Optional terminal app

On Julia 1.12 or newer install the [Julia app](https://pkgdocs.julialang.org/v1/apps/) once from the checkout with `using Pkg` and `Pkg.Apps.develop(path=pwd())`. Add the Julia depot's bin directory to your user PATH if prompted and open a new terminal. Run one of these commands from any folder.

```sh
mrireco
mrireco --port 8080
mrireco --help
```

Use `--input-root DIRECTORY` for an initial directory and `--no-browser` to pair manually in an interactive terminal. Keep private links out of logs. To stop the app, choose **Server** then **Stop server**, or press Ctrl+C in its terminal.

The **Siemens data** sidebar shortcut is in **Guided practice**. Use **Select file** or **Select folder** directly in **Reconstruction** for research data.

### Standalone development project

Use a separate Julia session for the standalone MRIRecoUI module. The integrated package exports a function with that name. From the repository root, install this development project's dependencies once and start the server.

```sh
julia --project=MRIRecoUI -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
julia --project=MRIRecoUI MRIRecoUI/bin/serve.jl
```

The server opens the default browser after a successful readiness check. Julia stays running. To request a particular port, add its number to the launch command.

```sh
julia --project=MRIRecoUI MRIRecoUI/bin/serve.jl 8080
```

If 8080 is busy, Julia automatically binds a different free port and prints the actual address. It leaves the other application running. The fallback need not be 8081. The standalone script defaults to zero, which asks the operating system to select a port. The only listening address is `127.0.0.1`.

## Inspect a local Siemens .dat

Choose **Inspect Siemens .dat** on the home screen. Inspection reads unpacked VD/VE RAID files without changing them. Writing a separate MRD requires explicit confirmation. This tool does not anonymize acquisitions. Use only trusted research files on an authorized local computer. All paired tabs can see the technical report.

1. Place a copy in a dedicated private folder outside version control. Choose **Select file** for automatic inspection. Alternatively, start Julia with the folder as the final argument. You can use the same directory for MRD and Siemens files. Each selector has its own list.

   ```powershell
   julia --project=MRIRecoUI MRIRecoUI/bin/serve.jl 8080 "C:\Example\ResearchCopies"
   ```

2. In the tab opened by Julia, select **Inspect Siemens .dat** and choose a numbered entry. Files appear in filename order with their sizes. Use **Refresh files** after adding or replacing a source. The browser cannot browse arbitrary paths.
3. Choose **Inspect file**. The reader lists the measurements in acquisition order. If just one contains candidate image profiles, Julia inspects it automatically. Otherwise select a one-based measurement number and choose **Inspect measurement**. Entries without image profiles are disabled.
4. Compare recorded channel count, channel IDs in column order, profile and sample counts, dwell time, zero-based centers and index ranges. For a Cartesian acquisition compare the encoded matrix with the base matrix. Readout oversampling can make the encoded width larger. The base width is a protocol hint. No image crop is applied.
5. Check coverage before deciding how to process the scan. **Full** means all encoded positions are accounted for under the reported header assumptions. **Partial** means some positions are absent. The percentage includes retained readout samples. Both counts exclude synchronization and auxiliary records. Mixed series, duplicate lines, invalid center placement or ambiguous slab defaults can prevent a meaningful coverage calculation.
6. **Cancel operation** stops the worker. **Clear report** removes the current selection and summary from the shared session. Closing the dialog alone keeps the report available.

A Pulseq hint or regridding flag cannot establish the ADC coordinates. The inspector withholds Cartesian coverage for these cases. Verify the sampling trajectory, timing and ordering separately. A successful read does not establish that the data can be reconstructed.

The reader checks every image profile in the selected measurement. It rejects changing matrix dimensions, duplicate channel IDs, reordered columns, unsupported packing, malformed lengths and nonfinite signal. If a measurement fails, inspect the file again to select a different measurement. For input limits, synthetic test data and validation steps see [Siemens inspection validation](test/siemens-validation.md).

### Inspect UTE and other 2D trajectories

For an MRD with embedded ADC coordinates, choose **Reconstruct my MRD → Load and inspect**. The report plots a sample of the trajectory and calculates the spacing between adjacent points within each readout. Files without an explicit normalization marker show unverified file units.

For a Siemens acquisition, use **Select file**, inspect the measurement and choose [**Select trajectory file**](trajectories.md) for MAT, NPZ, NPY, JLD2 or CSV. The **Check trajectory** shortcut also accepts an indexed CSV beside the original, such as `scan.dat.2.trajectory.csv` for measurement 2. Verify the source, matrix, FOV, dwell, spoke order and Δk range. You can inspect sampling without saving an MRD. **Save MRD** stores every ADC coordinate and checks the result on readback. The Cartesian reconstruction button remains unavailable for these samples.

See [2D trajectory inputs and validation](test/sampling-validation.md) for the CSV layout, an optional [Pulseq NPZ helper](bin/ute_sidecar.py), calibrated trapezoids and a generated example.

### Compare results

Choose **Pin as A** in the image viewer. Switch channels or reconstruct another result, then choose **Pin as B** and open **Compare** in the header. You can keep three views within a shared 192 MiB limit. Paired tabs share pins. Use linked slices and windows to inspect the same location and intensity range. Review **Effective settings** before requesting an absolute difference. Separate acquisitions can only be viewed side by side. Choose **Clear pins** before sharing the session with another person.

See [Compare reconstructed images](test/comparison-validation.md) for examples, compatibility rules, GPU selection and tests.

### Reconstruct radial or UTE data

1. Open **Inspect Siemens .dat → Inspect file → Check trajectory** with the matching CSV, or **Reconstruct my MRD → Load and inspect** with embedded normalized coordinates. A Siemens run reads the original measurement and CSV directly. Saving an MRD and supplying its proton frequency are optional for this reconstruction.
2. Review the trajectory preview, spacing, dwell and central sample fraction. Compare the spokes, acquisition order, orientation, grid and field of view with the scan protocol. Choose **Reconstruct radial** and **Confirm and reconstruct** only when these agree. Paired tabs can see the image.
3. MRIReco estimates sampling density from all ADC points, applies a density-weighted adjoint NUFFT and uses a circular field of view. The first run includes Julia compilation. Check the run details for the device used.
4. For multiple receivers the viewer opens in **RSS**. Choose **Channel**, select a receiver and switch between **Magnitude** and **Phase**. Single-channel runs retain the complex image. Review **Run summary** for the source and method. **Return to reconstruction** clears this run.

See [Radial reconstruction and validation](test/radial-validation.md) for accepted inputs, limitations and a reproducible comparison.

### Save a measurement as MRD

1. Under **Save as MRD**, compare the encoded grid and field of view with the scan protocol. Check the inferred fields. Resolve any conflicts in the source before continuing. Pulseq, regridding and unknown sampling require verified ADC coordinates before export. A supplied trajectory defines its own matrix and FOV.
2. Review the protocol frequency. When absent, enter the verified proton resonance frequency for that measurement in whole Hz. Do not use an approximate value based on field strength. The application cannot independently authenticate a supplied number.
3. Choose **Save MRD**, check the measurement number and frequency, then choose **Save locally**. Julia verifies the new file and publishes it as `verified-<random>.mrd` in the approved folder. Existing files are never replaced. The output retains sensitive raw signal. Keep the directory private. Clearing the report leaves saved files on disk.
4. Choose **Open saved MRD** to inspect that specific output. Choose **Select folder** to restore the folder catalog. Conversion preserves missing lines. Only eligible fully sampled groups can proceed to direct reconstruction. Files above 128 MiB require a separate Julia reader. Conversion accepts up to 1 GiB of image signal and 65,536 profiles.

See [Conversion validation](test/conversion-validation.md) for a generated example, schema checks, memory limits and readback guarantees.

## Inspect a local MRD file

1. Put trusted research copies in a dedicated private directory outside version control.
2. Use **Select file** for automatic inspection or pass the directory after the preferred port when starting the server. The real-file selector lists only files in that folder.

   ```powershell
   julia --project=MRIRecoUI MRIRecoUI/bin/serve.jl 8080 "C:\Example\MRD"
   ```

3. Choose **Reconstruction** and **Reconstruct my MRD**. If the phantom is open, choose **Return to practice** first. Select a numbered file and choose **Load and inspect**. The list shows extension and size in filename order. Julia reads the file locally. The browser receives no source name, path, raw samples or full XML.
4. Compare the encoded and reconstruction matrices, field of view, trajectory dimensions, acquired channel range and profile counts. A range indicates variation across profiles. This step includes all profiles before any flag-based filtering. The memory figure is an estimate for inspection buffers only.
5. Choose **Select folder** again after adding or replacing files, or **Refresh list** for a launch directory. **Cancel inspection** stops the worker. **Clear inspection** removes the report. Closing the dialog alone retains the report in the paired session.

The file suffix may be **.mrd**, **.h5** or **.hdf5**, in any letter case. The contents must be a supported ISMRMRD HDF5 acquisition with one encoding, an XML header and acquisition records under `/dataset`. Other MRD streams, arbitrary HDF5, image-only files, linked storage and compressed datasets are unsupported. Use up to 100 candidates directly in the selected directory, each at most 128 MiB. See the [public verification guide](verification.md).

### Prepare image profiles

Below the inspection summary, choose an acquired slice, contrast and repetition. The counters start at zero. Check the before and after counts, center indices, skipped samples and grid coverage. Click **Prepare profiles** to keep the selection in the current session. Use **Undo preparation** to choose again. Preparation keeps readout oversampling and the original file intact. See the [public verification guide](verification.md).

### Reconstruct a Cartesian image

1. Use **Reconstruct my MRD** to open the local selector. Select the numbered file and choose **Load and inspect**. Choose **Refresh list** if you just added the file.
2. In **Prepare image profiles**, select a slice, contrast and repetition. Review the counts and choose **Prepare profiles**. The selected group must cover the full Cartesian grid. Review the channel count, readout center, coverage and estimated buffer size. For a radial scan, use the trajectory panel instead.
3. Choose **Reconstruct with RSS** for multiple channels or **Reconstruct selected image** for one channel. The worker checks the source again and uses MRIReco.jl direct reconstruction. The first run may take several minutes while Julia compiles. All paired tabs can see the resulting image. Close any untrusted tabs before running.
4. For multichannel data, compare **RSS** with **Channel** at the same slice. Use the **Receiver** selector to choose a recorded column. **Phase** is available for a complex channel. Review **Run summary** for the encoded dimensions, channel count and readout center. The image uses the full encoded matrix, including readout oversampling. A smaller reconstruction matrix in the header does not trigger a crop. The viewer uses square display pixels in array order without anatomical reorientation or physical aspect correction. Windowing and cropping only affect the display.
5. Choose **Return to reconstruction** to discard the image and selection. To reconstruct another group, open the selector again. If a file changes or a run fails, return to reconstruction, refresh the list and repeat inspection. A zero-signal or nonfinite result cannot be displayed.

The worker rebuilds the placement plan from a fresh read of the same file, selects the requested counters, skips flagged profiles and edge samples, reverses marked readouts and orders phase lines. MRIReco receives the complete complex grid and encoded field of view. Raw samples stay local to Julia. The viewer receives 16-bit display values. This workflow provides no file export or diagnostic interpretation.

### Multichannel Cartesian MRD

- **RSS** is the square root of the sum of squared channel magnitudes at each voxel. Combining happens after direct reconstruction, without sensitivity maps. RSS has no phase. Magnitude views share the peak RSS of the entire selected group so changing channels or slices preserves relative brightness.
- **Channel** shows the complex output of one signal column. Numbers in the viewer start at 1 and follow file order. The reader checks the sample matrix against the active channel count and requires a consistent channel mask. A missing mask of all zeros is accepted. If a writer silently permuted columns without updating metadata, the reader cannot detect the change or recover physical receiver names.
- **Slice** in the viewer moves through the reconstructed z axis of a 3D encoding. The MRD slice counter in the preparation panel identifies an acquisition group and starts at zero. Separate 2D groups remain separate. Switching between RSS and a receiver keeps the current z position. **Reset display** returns to the middle plane and the combined magnitude.
- The worker accepts 1 to 64 recorded columns, 2 to 1024 samples on each in-plane axis and 1 to 1024 encoded partitions. The 128 MiB file limit and 65,536 profile limit still apply. Before allocating the dense grid, the reader adds an estimated 64 bytes per voxel per channel plus 64 bytes per voxel to the inspection budget. A total above 512 MiB blocks the run. This is an estimate of array buffers. Runtime, compilation and browser overhead are additional.
- A blocked group can still be inspected. Choose another group or a smaller acquisition. The app does not fill missing lines, combine incompatible masks, guess missing ADC coordinates or apply a Cartesian FFT to a radial acquisition.

See the [multichannel validation record](test/multichannel-validation.md) for the synthetic fixture, numerical comparisons and browser tests.

### Optional NVIDIA device check

The footer reports CUDA availability separately from the device used for computation. The integrated launcher checks for CUDA.jl in a separate process. If CUDA.jl is missing, Windows and Linux hosts with a working NVIDIA driver and a visible device can install it automatically in a dedicated MRIRecoUI-CUDA environment under the first Julia depot. This may require network access. The caller's active project remains unchanged. Missing drivers, unavailable packages or a failed probe leave CPU execution available. Loading CUDA manually is unnecessary.

For the standalone development project, prepare its optional environment with the same Julia version as the server and then restart MRIRecoUI.

```sh
julia --project=MRIRecoUI/cuda -e 'using Pkg; Pkg.instantiate()'
```

The first check can take several minutes to compile. If the optional environment has no manifest, the probe checks the active Julia project. The standalone launcher skips automatic installation. Use `serve(check_cuda=false)` or set `MRIRECOUI_CUDA=off` to skip discovery. This forces CPU execution.

With a functional CUDA device, every reconstruction starts on the GPU. The progress panel and completed run show the device used. If the GPU worker fails, the server retries once in a fresh CPU worker and displays **CPU fallback**. File reading, validation, trajectory preparation, operator setup, UI and downloads remain host tasks. The downloadable phantom recipe uses CPU for portability. See [device validation](test/radial-validation.md#device-selection) for details.

### Interactive Julia

Start `julia --project=MRIRecoUI` in the repository root. An existing named environment with this package developed locally can also be used with `julia --project=@MRIRecoUI`.

```julia
using MRIRecoUI
server = serve(port=8080)
status(server)
```

For an existing directory, use `server = serve(port=8080, input_root=raw"C:\Example\MRD")` instead.

To recover from a missing browser or pair another tab, run `pairing_url(server)` in that Julia session and open the returned private link. The ordinary printed server address intentionally contains no credentials. Each new link replaces any unused earlier link. Links are single use. Keep them out of logs and shared screenshots.

For manual startup, use this **instead of** the preceding launch.

```julia
using MRIRecoUI
server = serve(open_browser=false, grace_seconds=600)
pairing_url(server)
```

The terminal launcher waits for the server. If automatic opening is unavailable there, stop it with Ctrl+C and use the interactive procedure above. Do not close Julia while using the page.

## Run CG-SENSE

1. Reconstruct a multichannel 2D plane and open **CG-SENSE** beside the RSS result. Start with a fully sampled Cartesian MRD, a supported radial MRD, a Siemens UTE measurement with a verified trajectory companion, or multichannel practice.
2. For Cartesian data, use **Open calibration** to prepare ESPIRiT maps when available. Practice also offers its own maps. For radial data, explicitly select **Estimate from coil images**. This approximation includes object phase and may reproduce streaks. Treat the resulting phase as relative to those maps.
3. Choose **Run CG-SENSE**. Start with 10 iterations and an L2 weight of 0.001. The controls accept 1–50 iterations and a weight from 0 to 1. A larger weight penalizes image energy more strongly. Zero disables the L2 penalty.
4. Inspect magnitude, phase and **Normal equation residuals**. An iteration limit means the requested tolerance was still unmet. Use **Reuse last settings** to recover the previous parameters or **Restore preset** to start over.
5. Choose **Compare results** for a linked view. Leave two slots free for RSS and CG-SENSE. When the three-slot or 192 MiB limit prevents pinning, the result stays in the solver panel and existing pins remain intact. Whitening or channel compression changes the comparison basis and disables subtraction against the original RSS.

The solver prioritizes CUDA and retries on CPU if the CUDA worker fails. Check the device shown on the completed result. This 2D workflow accepts multichannel planes up to 4,194,304 pixel-channel values. For volumes use [Advanced 3D reconstruction](advanced-3d.md). See [CG-SENSE validation](test/sense-validation.md) for input handling, timing and numerical checks.

## Inspect advanced reconstruction plans

Open **Server → Inspect installed plans** to browse the types loaded from each available template. On a supported 2D multichannel plane, choose **CG-SENSE** or **CS-TV** and open **Inspect reconstruction plan**. Select the solver and penalty, sample weighting and regularization scale. See [advanced plans and examples](iterative-plans.md) for Wavelet L1, device behavior and reproducible comparisons.

## Compare RSS, CG-SENSE and CS-TV

Start with a supported multichannel **2D** reconstruction and an empty comparison board. You can use coil practice, a fully sampled Cartesian plane, or radial data with checked coordinates. The solver uses the same preparation and map options as CG-SENSE. Incomplete Cartesian grids and 3D volumes remain outside this workflow.

1. Run **CG-SENSE** and close its panel. Keep the two pins for RSS and CG-SENSE.
2. Open **CS-TV**. Keep the same map source and calibration. If you use **Estimate from coil images**, check the result for artifacts from the input images.
3. Choose **Run CS-TV**. Start with 6 ADMM iterations, TV strength 0.002, up to 5 CG steps and 10 TV steps per iteration. More steps increase computation. The first run also includes Julia compilation.
4. Review the stopping reason and expand **Primal and dual residuals**. Choose **Compare results** to examine the three magnitudes together. Match the window and zoom before judging differences. Whitening or compression can change intensity scales.

**Try changing one setting.** For a two-run experiment, start with RSS and one CS-TV pin. Increase only **TV strength** to 0.02 and run again. Compare a small edge and a flat region. Stronger smoothing can reduce variation and also obscure fine details. **Reuse last settings** undoes edits to the current controls. **Restore previous settings** recalls the preceding CS-TV parameters in this tab so you can rerun them. **Restore preset** returns to the default limits and weight. Existing pins are never overwritten when the board is full.

See [CS-TV validation](test/tv-validation.md) for the numerical reference, supported ranges and tests.

## Correct B₀ and model R₂* during readout

Start with the original RSS image of a supported multichannel 2D group. Keep it as a reference. Open **B₀ / RSS** for a field-aware adjoint or expand **B₀ and R₂* correction** inside **CG-SENSE** or **CS-TV**. The correction starts off. Every run starts from the original acquisition or its prepared Cartesian coil planes. A previous corrected result is never fed into the next solve.

1. Check the displayed dwell time and number of samples. For scanner data, enter the zero-based echo position after trimming. Fractional positions are supported. Enter zero only when the first ADC sample coincides with the echo. A nominal trajectory alone does not establish this.
2. Choose **Uniform field** for a known offset or **Registered CSV map** for spatial variation. Choose Hz or rad/s, review the frequency sign and multiplier, and supply R₂* in reciprocal seconds. Use zero for R₂* when modeling frequency alone.
3. For a spatial map, choose **Download zero-map CSV** to obtain a template matching the current grid and units. Fill the frequency and rate columns. Preserve the header, coordinates and row order. Select the file and review the preview and effective range. Verify registration externally, including the field of view, slice, pose and grid. Matching array dimensions alone cannot establish alignment.
4. Confirm timing, sign and registration. Run the reconstruction. Review the device, actual field operator, effective frequency, relaxation range and echo reference. Use **Compare results** against an uncorrected run with the same maps and solver settings.

**Advanced solver settings** exposes the relative tolerance and, for CS-TV, the ADMM penalty, inner CG tolerance and absolute tolerance. **Restore preset** resets solver controls. Field controls are shared between methods within a tab and stay separate from solver presets. Set **Field source** to **Off** explicitly before rerunning an uncorrected iterative baseline.

Check the reported field operator and compute device after each run. A 2D spatial map above the CUDA series limit can switch to CPU segmentation. The acquisition dwell, recorded channel count, geometry, density algorithm and memory limits are fixed. MRIRecoUI does not estimate or register a field map or fit a relaxation curve. See [field correction settings and validation](test/field-validation.md) for limits, numerical methods and tests.

## Inspect ESPIRiT calibration

Reconstruct a fully sampled multichannel 2D Cartesian MRD group with RSS. In the viewer, choose **Calibrate coils** and **Estimate maps**. Start with all channels. Review individual ESPIRiT maps, the corresponding coil images and the leading eigenvalue. Expand **Calibration spectrum** to see the selected subspace. This panel also works in coil practice.

Optional noise whitening requires matching noise profiles in the same MRD. Choose fewer **Output channels** to test coil compression and inspect retained energy. These controls create a separate calibration result. They leave the original RSS and any pinned images unchanged. Returning from the reconstruction clears the calibration.

The [shared coil basis](test/calibration-validation.md#r04-shared-coil-basis) keeps the measured signal and sensitivity maps aligned in 2D and 3D. For CG-SENSE and CS-TV, see [iterative plans and convergence](iterative-plans.md). See [ESPIRiT calibration and validation](test/calibration-validation.md) for the accepted inputs, GPU path, limits and tests.

## Explore receiver coils

Choose **Guided practice** and **Explore coils**, then **Start coil practice**. Julia creates a fully sampled 128 by 128 synthetic object and eight complex receive profiles around it. MRIReco reconstructs one complex image per signal column. Use **Reconstruct my MRD** for your own files. The smoothing exercise and comparison against known or imported maps are specific to practice. Use **Calibrate coils** for ESPIRiT on supported Cartesian data.

1. **RSS** combines the eight channel magnitudes by taking the square root of their summed squares. Phase is unavailable for this real image. Its peak sets the common brightness scale for all channel images.
2. **Channel** displays one receiver. Compare channels 1 and 5 at the same window settings. The bright regions move across the object because these simulated receivers are opposite each other. **Phase** displays angles in radians. Near-zero values are masked.
3. **Sensitivity** displays the selected channel's estimated complex sensitivity. Switch **Map source** between **Estimated** and **Known reference**. The magnitude scale runs from zero to one. The reference describes the simulated field even outside the object. The estimate has no reliable signal there. Its phase includes the common phase of the object.
4. **Reset display** restores RSS magnitude, the default window and the full image. **Return to practice** releases the result. Use **Stop and return to practice** during computation to cancel. Each paired tab can inspect a different channel without rerunning Julia.

The estimator applies four passes of a separable three-tap filter with weights 1/4, 1/2, 1/4 along each spatial axis, replicating edge values. It divides the smoothed complex coil vector by its RSS where the smoothed RSS exceeds 1% of its peak. Elsewhere the maps are zero. This is a relative estimate for learning. It does not calibrate scanner data or run an iterative reconstruction.

### Compare an external practice map

With an approved input directory, place a trusted, self-contained file named `practice.coil.h5` directly in that directory. Choose **Explore coils**, expand **Compare an external sensitivity map**, then select **Start with local maps**. Open **Sensitivity** and choose **Imported**. This replaces the comparison reference only. It does not alter the generated signal, estimate or RSS. All paired tabs can view imported maps.

This optional exercise requires calibration for the **same simulated array**. An unrelated patient map cannot be validated against this phantom. The reader accepts at most 4 MiB and four required uncompressed one-dimensional numeric HDF5 datasets at the root. Use Julia column-major order with x varying fastest, then y, then channel.

| Dataset | Julia type | Contents |
| --- | --- | --- |
| `grid` | Int32 | [128, 128, 8] |
| `channels` | Int32 | [1, 2, 3, 4, 5, 6, 7, 8] in signal order |
| `real` | Float32 | 131,072 real components |
| `imag` | Float32 | 131,072 imaginary components |

The reader checks finite complex values, channel order and support. Nonzero vectors must have unit norm within 0.001. Every pixel above 1% of peak signal RSS must be covered. The relative residual after projection onto the map vector must be below 5% at each such pixel. A common phase offset is allowed. If the check fails, return to practice and try the known reference. A reproducible file writer is included in [the coil tests](test/coils.jl).

The array estimate is 13 MiB for this training grid. It excludes compilation, the Julia runtime, native libraries and browser buffers. The worker sends only the requested 16-bit display plane to each tab. For the numerical and browser test procedures, see [coil validation](test/coil-validation.md).

## Reconstruct a phantom

1. Choose **Guided practice** and **Reconstruct Cartesian phantom**. This always uses the Cartesian example, even if you selected Radial in the separate practice lesson.
2. Follow the checklist as Julia creates the test object, samples its signal in Cartesian k-space and runs direct reconstruction. The first launch may spend several minutes compiling packages. **Help** and **Server** remain available.
3. When **Magnitude image ready** appears, look for the small bright circle at the upper left and a larger disk at the lower right of slice 3. Magnitude is normalized for display using one peak across the five slices.
4. Refresh to see the current run again. **Run again** starts a new calculation. **Return to practice** discards the result. During computation, **Stop and return to practice** stops the worker. Your practice choices are preserved.

If the worker fails, check the Julia terminal, verify that the package installation above completed in the active project, restart the server and try again. In an existing named environment, run `using Pkg; Pkg.resolve(); Pkg.instantiate()` after upgrading from M02.

## Explore the image

Use the panel toggle beside MRIRecoUI to open or close the sidebar. On desktop the sidebar spans the workspace from header to footer and scrolls independently. The setting is remembered in this tab. On narrow screens the panel starts closed. Tap the same header button to open it and the double chevron inside to close it. The footer identifies the active view.

- **Slice** is available for 3D MRD results and the five-plane phantom. The phantom starts at 3 of 5. Use the minus and plus buttons, or enter an integer and press Enter. Each phantom slice is an independently encoded 2D plane.
- **Magnitude** shows signal strength. **Phase** shows the complex angle in radians. Black masks very weak signal. The X and Y arrows indicate array directions only.
- **Center** moves the middle of the visible intensity range. Reduce **Width** to increase contrast. The legend shows the current range. These controls change the display only.
- **Center crop** removes one eighth of each axis at both edges, rounded down. For the phantom this shows the middle 96 × 96 pixels of the 128 × 128 plane. **Reset display** restores the full middle magnitude slice and default window. Reload also resets the view. Neither action reconstructs again.
- **Run summary** shows the effective reconstruction settings and dependency versions.

## Replay the synthetic phantom in Julia

Open **Julia recipe** and choose **Copy recipe** or **Save .jl**. If the browser blocks clipboard access, copy the selected text manually. Save the script as `phantom.jl`. Run it from the checkout root with the instantiated root project to use the fork's direct plan.

```sh
julia --startup-file=no --threads=1 --project=. phantom.jl
```

The standalone `--project=MRIRecoUI` environment can also run the script. Check **Server → Reconstruction engine** before comparing versions. An older standalone MRIReco without the plan API uses the compatibility route. For interactive use, start Julia with the same options and run the following in a fresh session.

```julia
include("phantom.jl")
size(volume)                  # (128, 128, 5)
magnitude = abs.(volume[:, :, 3])
phase = angle.(volume[:, :, 3])
```

The script recreates the full complex result and checks it against the known input. It contains the scientific code and recorded versions. It does not install packages, embed a session key or include temporary browser settings. See the [public verification guide](verification.md).

## Try the guide

Select **Guided practice** or **Open practice**. Choose **Inspect example MRD → Load and inspect** for a built-in Cartesian acquisition with 32 profiles, 32 samples per profile and one recorded channel. This selector never lists local files. **Back to reconstruction** returns to real files without resetting your lesson.

These practice choices explain more advanced methods. They do not configure the MRD reconstruction above.

1. In **Source**, keep **Cartesian** selected and choose **Continue**.
2. In **Prepare**, choose **Check sample**. This example has a known grid.
3. In **Reconstruct**, start with **RSS** or select **CG-SENSE** or **CS-TV**. Read what the method uses and choose **Compare methods**.
4. In **Compare**, review the requirements of all three methods. Choose **Review choices**.
5. In **Export**, check your selection and choose **Finish practice**. This is a summary only.

For a second exercise, return to **Source**, select **Radial** and confirm the change. Choose **Continue** and **Check sample**. When the guide reports missing positions, choose **Attach example coordinates**, then **Retry check**. This changes a simulated flag. Real coordinates are never inferred or loaded.

Use Tab or Shift+Tab to move and Enter or Space to select. **Help** opens instructions. Escape dismisses the dialog. Return to any unlocked step to revise a choice. Switching samples clears later choices. Changing the method reopens comparison and review. **Reset practice** asks for confirmation and restores the Cartesian example. Refreshing the page preserves progress while the server is running.

## Reusable alerts

The local browser bundle provides `MRIRecoAlert.show(icon, message, options)`. Use the same component for all session decisions. For a simple message, only the icon and message are needed.

```js
await MRIRecoAlert.show("success", "Your image is ready");

const restart = await MRIRecoAlert.show("reset", "Start over?", {
  detail: "You’ll return to the Cartesian example and lose your current practice choices.",
  action: "Start over",
  back: "Keep practicing"
});
```

Supported icons are `info`, `success`, `warning`, `error`, `reset`, `switch` and `stop`. Unknown names use the information icon. Text is inserted literally. The promise returns true only when the user accepts. Escape, the back button, `MRIRecoAlert.dismiss()` and a second request while a dialog is pending return false. The safer choice receives initial focus. Recheck controller ownership and the relevant revision before applying a delayed action.

The component uses a local dialog, SVG paths and CSS with reduced-motion support. It needs no external script, CDN or additional server. The browser test exercises changing samples, restarting practice and stopping the server, including cancellation, keyboard focus and narrow screens.

## Check the connection

1. Confirm **Connected** and open **Server** to see the address and diagnostic controls.
2. Choose **Run check**. Refresh during the run. The same job number and progress should return. A reload does not submit a new job.
3. Use **Cancel check**, or wait for **Passed**. A completed check demonstrates browser communication only.
4. To switch control between paired tabs, choose **Release control** and then **Take control** in the other tab. A secondary connection starts read-only. The first connection after all tabs disconnect receives control.
5. Choose **Stop server** and confirm. An active check is cancelled. In Julia, `close(server)` stops an instance and `wait(server)` waits for shutdown. Ctrl+C stops the terminal launcher.

Closing the last connected tab starts a ten-minute grace period by default. Leave Julia running to reconnect. An instance that has never paired waits for an initial connection. If the page has lost its session, issue a new link from Julia. If Julia has exited, start a new server.

## Scope and troubleshooting

- **No connection.** Check the Julia process, browser session storage and the current port. Use the exact loopback origin printed by the server. Do not swap `localhost` for the numeric host.
- **Expired link.** Obtain a new private link. An old link is not a permanent bookmark.
- **It chose another port.** This is expected when a port is occupied. Invalid port numbers and unrelated bind errors are rejected.
- **No network access.** Installation may require internet access. The diagnostic HTML, CSS and JavaScript are local. The browser needs a loopback HTTP and WebSocket connection.
- **Multiple installations.** Keep this checkout available when using a named environment with a path dependency. Re-instantiate in a separate environment for each Julia version.

The server is intended for one user on the same machine. Never forward, proxy or expose it on a network. The initial link includes a private fragment, which the page removes before pairing. The browser stores the session key in per-tab session storage. Local browser extensions, history synchronization or command-line inspection may still expose credentials. Paired tabs share inspection summaries and reconstructed images. Only use trusted acquisitions you are authorized to inspect. An alias does not anonymize a source file.

See the [public verification guide](verification.md).

## Optional DICOM output

[Export derived magnitude](dicom.md) from local reconstructions after verifying image geometry. An ordered UTE series uses one scale per method and preserves the confirmed echo times.

## Standalone k-space

[Load a complex signal matrix](kspace.md) from MAT, NPY, NPZ, JLD2 or CSV. Assign the axes and select Cartesian 2D or 3D, radial 2D or 3D, spiral-out 2D, stack of spirals or explicit 3D sampling. Non-Cartesian modes require matching ADC coordinates.
