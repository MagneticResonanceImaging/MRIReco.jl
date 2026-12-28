# UTE batches and optional multi-echo scaling

Use **Reconstruction → Select folder** for separate 2D Siemens UTE acquisitions from one protocol. Pick two or more files, one measurement per file. A **position** is the one-based order of an image in this batch. **TE** is the time of the echo. Neither represents the zero-based ADC sample used by the single-image B0 controls.

By default each 2D file has its own reconstruction. Sharing maps, aligning images or choosing a common gain leaves the inverse problems independent. Choose **Joint CG-SENSE** to couple the complex images. For joint CG-SENSE with aligned volumetric contrasts in a single MRD, see [3D echo reconstruction](volume-echo.md).

## Joint CG-SENSE for a folder

1. Open **UTE batch / Multi-echo review** and include two to eight multichannel radial measurements. Validate the trajectory for each measurement or explicitly approve reuse. Distinct readout lengths are allowed. Confirm the same grid, FOV, receiver gain, region, coil order and spatial correspondence. If pose information is missing, check the geometry externally.
2. Enter the measured TE and unit for each row. Review positions and use **Order by verified TE**. A filename can suggest a value. Confirm its meaning before using it. Duplicate times and gaps below one nanosecond are rejected.
3. Select **Joint CG-SENSE**. This selects CG-SENSE and one shared scale. Adjust the iteration cap, absolute L2 weight, relative tolerance and temporal coupling. Start with the full basis and a small positive coupling. Set the optional translation controls only for matching slices. Registration estimates shifts before the joint solve.
4. Choose a [temporal basis](volume-echo.md#temporal-basis-and-bins). Verify the region and acquisition settings and choose **Reconstruct series**. Joint mode uses one forward operator per measurement, shared maps from the first echo and the same temporal objective as 3D. CUDA is preferred. If the GPU run fails, the worker retries on CPU. The joint buffer estimate is limited to 5 GiB.
5. Move the echo slider. The independent CG-SENSE reference and the joint image share the same preview window. Both use the same corrected inputs, absolute L2 weight and stopping settings. Optional **Original** shows the unaligned guide reconstruction. Strong coupling, phase changes and low ranks can alter amplitudes even with a common display scale. Inspect the independent result before interpreting relative brightness.

With Julia output enabled, `series.jld2` contains complex `image` and `independent` stacks in increasing TE order. NumPy and PNG use an additional `-independent` suffix. Settings store the basis, solver route and convergence. DICOM and the mean magnitude curve refer to the primary result. Save a private project to replay the settings and reconnect the original files. This workflow reconstructs images only.

## Choose a scale

Open **UTE batch / Multi-echo review**. The checkbox **Preserve relative signal across echoes with one shared scale** starts unchecked for each new selection. Changing it clears the confirmation. Sharing a trajectory and registering images are separate decisions.

**Independent images (default)**. Keep the box clear for unrelated images acquired with compatible settings. Set each position and measurement, verify trajectories, select the method and confirm. No echo times are required or exported. The image slider shows the current gain. Each image has its own peak, 16-bit gain, display percentile and, for iterative methods, sensitivity maps. Two equally bright previews may have very different measured magnitudes. Use floating-point magnitudes for numerical work. The decay chart stays hidden.

**Comparable echoes**. Select the checkbox for a verified echo train. The message explains the common gain and display window. For example, two peaks of 100 and 25 produce codes of 65535 and 16383 with a shared scale. With independent scaling both peaks reach 65535. Shared scaling preserves the measured ratio up to quantization. It cannot recover signal lost during acquisition. It does not perform relaxation fitting.

Independent outputs use `MRIRecoUI-Batch-<id>/<method>/` and `image-NNN` filenames. Settings include per-image peaks, gains and windows. JLD2 stores `shared_scale=false`, vectors of gains and peaks, and per-image maps for iterative methods. DICOM uses the reviewed plane and a separate rescale slope for each image. No echo time or spatial displacement is invented. The existing common protocol checks apply in either mode. Projects retain the chosen scale policy. Older projects replay with their original shared scale.

## First multi-echo series

1. Choose the output formats under **Save beside the input**. Keep Julia enabled for quantitative work. Clear all three for preview only.
2. Open one acquisition in the numbered list. Select the imaging measurement. Use [Select trajectory file](trajectories.md) to confirm the correct ADC nodes, orientation, units, grid and FOV. In **Series review** select **Make this file available as the shared trajectory** only when the same file and mapping apply. Validate, inspect the plot and close the inspector. For distinct trajectories, validate each individually. An individually validated measurement takes precedence over the shared file.
3. Expand **UTE batch / Multi-echo review** and enable **Preserve relative signal across echoes with one shared scale**. Uncheck unrelated or incompatible files. Enter each measurement number. **Copy first measurement to empty rows** is a shortcut when those numbers agree. Check them against the inspector.
4. Set **Verified value (TE)** and **Time unit** per included file. The inspector's verified TE is reused when available. **Fill empty TE from name hints** copies a single explicit token such as `TE30us`, `TE0.5ms` or `TE_0.001s`. Missing or ambiguous hints require manual entry. The filename is only a clue. Verify every value against the sequence or acquisition log.
5. Set positions 1 through N or choose **Order by verified TE**. For example, position 1 can be 30 us, position 2 can be 100 us and position 3 can be 0.5 ms. Duplicate positions, missing times and non-increasing times block the run. Changing the folder or reordering the main acquisition list clears trajectory approvals. Use the position fields inside the series panel to preserve them.
6. Select RSS, CG-SENSE or CS-TV. Start with RSS to inspect the data. For iterative runs choose iterations and regularization weight. CS-TV also exposes CG and TV steps. The same settings apply to all echoes. By default, smooth sensitivity maps are estimated from the first included echo and reused. See [receiver map import and field correction](echo-maps.md) for the optional calibrated workflow. Outside joint mode the solver uses MRIReco's measurement-based regularization normalization. Effective weights and convergence can differ per echo and are recorded for review.
7. Leave **Align images to the first image** off for different regions or when motion correction is unnecessary. For a repeated slice, see [Optional spatial registration](#optional-spatial-registration). Confirm the assignments and choose **Reconstruct series**. CUDA is preferred. A failed GPU worker can retry the entire series on CPU. Invalid input or incompatible geometry stops the batch. Check device and status before interpreting results. **Cancel series** stops the active worker. A completed batch gets a new output directory.
8. Move **Review image** to inspect the images under one display window. The plot and table use mean magnitude across the full image relative to the first included echo. Background and artifacts affect this statistic. This batch mode does not perform an ROI fit, field correction or relaxation estimation.

## Shared scale and echo files

Each run handles one reconstruction method. Following the DIIA radial export convention, let M be the largest absolute pixel value over every echo of that method. The global gain is 65535 / M. An unsigned code is the truncated, clipped value of 65535 × magnitude / M. Approximate magnitude is code / gain. The quantization error is at most one code step. Julia and NumPy floating-point magnitudes retain the unscaled values. Use these for quantitative analysis.

The display ceiling is the largest per-echo magnitude percentile, default 99.9, falling back to M if zero. Only the preview and PNG use this ceiling. Every preview has unit additional gain. A common numeric scale cannot compensate for receiver gain changes, motion, different coil configurations or nonlinear reconstruction bias.

Each saved run creates `MRIRecoUI-TE-<id>/<method>/` beside the input files. Keep these outputs private.

| File | Contents |
| --- | --- |
| settings.json | Method, actual device, scale, display window, software, controls, file numbers, ordered TE in ms, trajectory metadata and per-echo statistics |
| julia/series.jld2 | magnitude and codes with axes (x, y, echo), te_ms, peak, gain and settings_json. Iterative results also include complex image and maps. The writer verifies timing, gain, magnitudes and codes before publication. |
| png/echo-NNN.png | Shared-window display preview |
| numpy/echo-NNN-*.npy | Float32 magnitude and UInt16 codes, plus complex output for iterative reconstruction |

The worker checks the original file stamps, trajectory and sampling for each echo. It compares the matrix, FOV, recorded channel IDs in order, sample and profile counts, dwell, source class and coordinate orientation. Verify physical correspondence, receiver settings and actual gradient timing independently. Split grouped acquisitions first. The batch supports 2–100 acquisitions, at least two channels and up to 16,777,216 reconstructed pixels in total, subject to the single-image limits.

## Verification

Run `julia --project=MRIRecoUI MRIRecoUI/test/echo_series.jl` to check ordering, TE conversion, missing inputs, scaling and quantization. With the optional Chromium test dependencies, set MRIUI_WORKSPACE=1 and MRIUI_ECHO=1 and run `node MRIRecoUI/test/browser.cjs`. Add MRIUI_INDEPENDENT=1 for the independent path or MRIUI_M19=1 to check joint binning, reference previews and project capture. The test uses synthetic scans and a deterministic local picker.

## Optional spatial registration

**Alignment starts off.** Leave it off when files cover different regions or slices. For unrelated anatomy, reconstruct independently and avoid interpreting the whole-image means as a decay curve. Even with alignment off, a quantitative series requires compatible geometry and channels.

To correct small in-plane translations of the same anatomy, first verify position 1 and its TE. Enable **Align images to the first image** and confirm **All included echoes show the same region and slice**. This choice is independent of filename hints. The first included echo is the fixed reference and is never shifted. Check the input order again before running. Selecting another folder resets the option.

### Choosing the registration image

- **CS-TV** follows the DIIA joint UTE approach. It estimates a translation from the CS-TV magnitude of each echo relative to the first. With RSS or CG-SENSE as the output, the worker computes extra CS-TV guide images. The guide defaults to three outer iterations, two CG steps, four TV steps and a weight of 0.002. With CS-TV output, the reconstruction itself provides the guide.
- **Selected method** uses the original output of the chosen method. This avoids separate guide reconstructions and can produce different translations when noise or contrast changes.

The CPU estimates a translation by maximizing the enhanced correlation coefficient (ECC) on temporary contrast-normalized magnitudes. It uses a bilinear sampling model over the valid interior. The resampled magnitudes are used only for the estimate. The worker applies a complex phase ramp to every acquired sample of every coil before reconstructing the moving echo again. With coordinates in cycles/pixel and a correction in pixels, the multiplier is `exp(-2πi (kx dx + ky dy))`. The displacement is the correction applied to the moving image in array axis order. A positive X shift increases the first index. CUDA handles the phase ramp and supported reconstructions when available. The same map basis and reconstruction controls are reused.

### Limits and review

The default maximum shift is six pixels, capped at 12/256 of the shorter image dimension. The default step tolerance is 0.00001 pixels, the iteration limit is 500 and the minimum final correlation is 0.5. A flat image, ill-conditioned gradient matrix, excessive shift, failed convergence, low final correlation or correlation drop greater than 0.00001 stops the entire run. No partial batch is published. Check the file, reference and image contrast before retrying. Turn alignment off to inspect the original series.

Compare **Original** and **Aligned** under the same display ceiling. The readout reports X and Y correction, iteration count and full-image magnitude correlation against the first echo before and after reconstruction. The series gain and mean curve use the final output. Correlation alone cannot establish anatomical correspondence. Inspect landmarks and boundary artifacts. This model does not correct rotations, through-plane movement, deformation or differences in anatomy.

With alignment enabled, **settings.json** records the configuration and per-echo shifts and correlations. **series.jld2** adds `unaligned` (x, y, echo) and `shift_xy_px` (2, echo). The original RSS has zero imaginary component. The existing magnitude, codes and iterative image datasets represent the aligned output. PNG and NumPy exports include additional `-unaligned` files. When alignment is off, the original reconstruction remains the primary output and no extra registration datasets are created.

Run `julia --project=MRIRecoUI MRIRecoUI/test/echo_registration.jl` to test consent, known fractional translations, phase sign, coil consistency, flat images and convergence limits. Run the multi-echo browser test with MRIUI_REGISTER=1 for the opt-in case and with MRIUI_REGISTER=0 for the default case.

## Optional DICOM output

[Export derived magnitude](dicom.md) from local reconstructions after verifying image geometry. An ordered UTE series uses one scale per method and preserves the confirmed echo times.
