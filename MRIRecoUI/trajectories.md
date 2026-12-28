# Select a 2D trajectory for Siemens data

## First reconstruction

1. Open **Reconstruction**, choose **Select file** and select the Siemens .dat. If there are multiple imaging measurements, inspect the one corresponding to your sequence. Measurement numbers start at one.
2. Check **2D sampling trajectory**. Match the profile count, samples per profile and ADC dwell. A regular Cartesian acquisition with verified coverage uses encoding indices directly. An unverified grid, a Pulseq hint or a ramp flag alone cannot establish the sampling coordinates. For regridded data confirm the actual sampling state before proceeding.
3. Use **Review source** for a [matching neighboring file](guided-reconstruction.md) or choose **Select trajectory file**. Select the MAT, NPZ, NPY, JLD2 or CSV in its original folder. A special filename is unnecessary. Julia reads the file locally. The browser uses a session identifier and receives a technical summary.
4. Select the source, units, axis layout, component order, even reconstruction matrix, FOV and slice extent. Check the physical values against the protocol. Enter dataset names only if necessary. The UTE preset fills example values and clears confirmation.
5. Confirm that the sequence and ADC order match, then choose **Validate trajectory**. Inspect the plot and spacing report. A preview uses up to 64 profiles and 24 samples each. All samples participate in validation. Use **Change trajectory** to start again.
6. Choose **Reconstruct radial** and confirm the physical mapping. Alternatively, **Save MRD** writes the validated coordinates with the signal. If frequency is missing, supply the verified frequency in Hz. Keep the source and coordinate files unchanged for subsequent reconstruction, conversion or iterative runs.

## Pulseq example

The tested 2D UTE example has 1,572 profiles with 500 ADC samples each, or 786,000 coordinate pairs. Dwell is 1.7 microseconds. For this sequence **Use UTE example settings** selects nominal cycles/m, samples fastest, XY, 128 by 128 pixels and 140 by 140 by 10 mm. These values are specific to the example. A matching count alone cannot establish the sequence, orientation or FOV.

For a Pulseq NPZ, leave **Dataset names** empty to use `ktraj_adc_x` and `ktraj_adc_y`. The continuous gradient raster `ktraj_x` and `ktraj_y` can be much longer than the ADC vectors. If present, `t_adc` or `t` must be a vector in seconds with one value per sample, increasing timestamps and the measured dwell inside each profile. Inter-profile gaps may differ. Without timing data the report explicitly identifies the acquisition as the sole dwell source. Nominal trajectories cannot establish measured gradient delays.

## Supported inputs

| Format | Contract |
| --- | --- |
| MAT | Numeric level 5 arrays or unfiltered HDF5 datasets. See [standalone k-space](kspace.md) for supported types. |
| NPZ | Numeric NPY members. Automatic pairs include ktraj_adc_x and ktraj_adc_y, kx and ky, or x and y. Packed aliases include ktraj_adc, ktraj, trajectory and nodes. For a custom pair enter names such as `coord_x,coord_y` without .npy. |
| NPY | One packed Float32 or Float64 array. Both byte orders and C and Fortran storage are supported. Object arrays and pickle are unsupported. |
| JLD2 | Plain uncompressed top-level Float32 or Float64 datasets with the same naming rules as NPZ. Numeric HDF5 access avoids reconstructing Julia objects. External storage, links and filters are rejected. |
| CSV | A kx,ky header followed by one coordinate pair per row, or profile,sample,kx,ky with one-based profile and sample counters in acquisition order. Column order may vary. The indexed metadata CSV and calibrated trapezoid format also remain supported. |

The existing **Check trajectory** shortcut still checks an adjacent indexed CSV such as `scan.dat.2.trajectory.csv`. A selected indexed metadata CSV supplies its own units and geometry. It bypasses manual array fields and follows the existing CSV validation rules.

## Axis and unit conventions

S is the usable sample count, P the acquired profile count and D the two components. MRIReco receives Float32 coordinates shaped (2,S,P) in cycles/pixel. The picker accepts permutations of these three axes, separate arrays shaped (S,P) or (P,S), and packed matrices (2,S×P) or (S×P,2). Singleton axes are removed. With split arrays, treat the component axis as first. Select the layout matching the file's logical shape after decoding storage order.

- **Detect unique axes** requires a single matching permutation. For equal lengths choose axes explicitly.
- **Flat, samples fastest** means the first S points belong to profile one. **Flat, profiles fastest** means the first P points contain sample one of every profile. The validated time vector, if present, must follow chronological ADC order.
- XY and YX assign the input components to physical axes. The importer never sorts spokes by angle or estimates polarity from the plot.
- Physical cycles/m are multiplied by the corresponding voxel spacing in metres. Radians are first divided by 2π. Centered grid offsets are divided by the corresponding matrix dimension and require zero at the origin. Cycles/pixel pass through unchanged. There is no rescaling by the maximum observed radius.

The importer checks for changed files, incorrect counts, missing components, nonfinite coordinates, unsupported geometry, out-of-range values, repeated or reversed steps and invalid timing. Straight spokes must cross or extrapolate through the origin and cover more than one direction. Variable spacing is preserved. Density compensation is computed separately during reconstruction. No automatic trimming, interpolation, echo splitting, patient orientation inference or gradient-delay correction is performed.

## Limits and verification

Use trusted local research data. The selection limit is 128 MiB. NPZ permits up to 64 simple member names, 128 MiB per member and 256 MiB declared uncompressed total. Dataset names use letters, digits and underscores. A selected numeric array is limited to eight million elements. Direct 2D radial reconstruction requires an even 8–1024 grid, up to one million points, at most 64 channels and the existing memory checks. Unsupported groups, trimmed or reversed data, arbitrary 3D trajectories and spiral acquisitions require a separately verified path.

Run `julia --project=MRIRecoUI MRIRecoUI/test/trajectory_arrays.jl` for the synthetic tests. The optional Chromium workspace test exercises the selector with a deterministic test dialog. Numerical tests cover permutations, units, timing, corruption, missing samples, source mutation, Cartesian routing and MRD coordinate readback. Private acquisition files and generated images are excluded from the repository.

## T04. Check the trajectory before reconstruction

1. Open **Reconstruction**, choose **Select file** or **Select folder**, inspect a Siemens acquisition and choose the intended measurement. Use **Select trajectory file**. The dataset table lists numeric array shapes and types for MAT, NPY, NPZ and JLD2. Unrecognized names are hidden. In MAT, NPZ or JLD2 you can enter a packed dataset number such as `#3` or a pair such as `#1,#2` in the dataset field. Check the indices for each new file.
2. Set the source, units, matrix and FOV from the protocol. Choose an explicit layout to enable **Transpose sample / profile**. This toggles the interpretation of sample and profile axes or flat ordering. **Component order** swaps X and Y. X and Y polarity apply to the resulting axes. These controls leave the input untouched.
3. Confirm the settings and choose **Validate trajectory**. Check the original shape and the normalized (2, samples, profiles) shape. The XY preview marks the start in green and the final direction in orange on up to eight profiles. This visual check cannot establish scanner orientation.
4. Move the **ADC sample** slider to compare radius, step length and relative root-sum-of-squares signal from the first acquired profile. Each line has its own vertical scale. Up to 512 displayed positions include both endpoints. Each step uses the immediately preceding acquired position. Sample one has no preceding step. The signal is divided by its displayed peak for this chart only. This preview does not modify reconstruction values or estimate gradient delays.
5. **Edit mapping** retains the controls. **Reset mapping** restores the original input with empty defaults. Both withdraw reconstruction approval until the settings are confirmed and validated again.

### Optional series review

Select the folder first. Put the acquisitions in order before validating. Reordering or replacing the selection clears the review. Open each measurement separately. Choose **Independent scan** for unrelated data. For a series, enter the verified TE, TI, TR or delay and select the same time unit for each row. Values must increase strictly in workspace order, then measurement order. Echo IDs are zero-based. The table lists up to 64 echo IDs per inspected measurement. Grouped acquisitions must be separated before use.

Choose **Make this file available as the shared trajectory** on the first row and **Use shared trajectory** on the next, or choose a different file for each row. Only the file is reused. Confirm the mapping and timing separately each time. Each participating row must match matrix, FOV, sample and profile counts, dwell, channel IDs, component order and polarity. Dwell comes from the measurement when no ADC time vector is available. Confirm actual spoke order and protocol correspondence independently.

The table records review status. Reopening a measurement requires fresh validation. Reconstruction runs on the current measurement. For separate UTE files, continue in [Multi-echo UTE](echo-series.md) for batch reconstruction and a common magnitude scale. Keep quantitative source arrays for later analysis.

## T05. Reconstruct and replay

1. Keep **Julia (.jld2)** selected under **Save beside the input**. With a validated 2D Siemens trajectory, run **Reconstruct radial**. The direct image uses a single channel or RSS. CG-SENSE and CS-TV use the same validated coordinates when you run them from the multichannel result. A changed input requires a fresh inspection.
2. Check the device reported for each result. Supported jobs try CUDA first when available and record a CPU fallback if the GPU attempt fails. File parsing, validation and export run on the CPU.
3. Open the method folder beside the input. **settings.json** reports the actual device, software versions, source class, measurement, grid, FOV, units, signed conversion factors, layout, selected dataset numbers, exclusions, warnings and timing source for a manually mapped array. Dataset numbers refer to the original archive. Custom dataset names and input paths are omitted.
4. **julia/reconstruction.jld2** holds quantitative image data. **julia/trajectory.jld2** contains normalized Float32 `nodes` in (2, samples, profiles) order and a Float64 `t_adc` vector in seconds when supplied. The export worker checks both arrays through the numeric reader before publishing the folder. This companion applies to radial Siemens inputs. **Save MRD** remains a separate option for storing signal, coordinates and header dwell with full profile readback. MRD dwell alone cannot reproduce an absolute ADC time vector.
5. To repeat after a restart, choose the same signal and measurement. Select **trajectory.jld2** with **Select trajectory file**, then **Use normalized nodes**. This selects cycles/pixel, XY, positive polarity and the component/sample/profile layout. Confirm the original source class, matrix and FOV from **settings.json**. For integrated gradient coordinates select explicit coordinates. Leave the original scale factors and flips unapplied because the nodes already include them. Validate, inspect the preview, then choose the same reconstruction and controls. Keep original sensitivity and field maps separately if needed.

### Correction timing and validation

B0 correction references each spoke to its selected zero-based echo sample. For fractional echo positions it interpolates between adjacent ADC times. Subtraction occurs in Float64 before conversion to Float32 seconds. With no ADC vector the solver uses the recorded dwell. Timing validation requires strictly increasing ADC seconds and checks within-profile intervals against the acquisition dwell. Nonuniform k-space spacing is supported independently of this time check.

Run `julia --project=MRIRecoUI MRIRecoUI/test/trajectory_parity.jl` for the asymmetric phantom, C and Fortran layouts, axis permutations, unit conversion, compressed NPZ, complex direct comparison, signal scaling and echo timing tests. Run `MRIRecoUI/test/trajectory_arrays.jl` in the same project to verify normalized JLD2 and MRD round trips. The CPU direct relative L2 threshold is 1e-5. CUDA direct comparisons use 1e-4. Treat iterative differences as measurements until repeated runs establish bounds for the chosen hardware, solver and settings.
