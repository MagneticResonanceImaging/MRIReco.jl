# Advanced 3D reconstruction

For multiple contrasts in one MRD, see [3D echo series](volume-echo.md).

## First run

1. Start in **Reconstruction**. Open a supported multichannel [MRD volume](volume-import.md), [Siemens measurement](siemens-volume.md) or prepared numeric acquisition. Reconstruct one group first. For a synthetic example, use **Guided practice → 3D spiral lab → Four / RSS**.
2. Choose **Advanced 3D reconstruction** beside **Open 3D viewer**. Begin with CG-SENSE. Review the grid, number of channels, memory estimate and acquisition type.
3. Keep the recorded channel count to skip compression. For a large volume the field may start empty. Choose a rank in the displayed range. Check retained energy after the run. More retained channels generally preserve more information and require more memory.
4. Choose the calibration and encoding options below. Select **Run 3D reconstruction**. Inspect the actual device, achieved iteration count, stopping reason and residual history. First use may take several minutes while Julia compiles the worker.
5. Open **Compare in 3D viewer**. In the channel selector choose the advanced result, a sensitivity map, an original receiver or RSS. The crosshairs remain at the same voxel. Switch to phase only for a complex image. Look for unsupported regions, edge artifacts and phase discontinuities. The display scales the advanced image by its own maximum and sensitivity magnitudes against one. Read voxel values for a numerical comparison.

A new run replaces the previous advanced preview. Cancel stops the worker. The original reconstruction remains available. See [3D projects and export](volume-projects.md) to save or replay advanced results.

## What each method computes

| Choice | Encoding and penalty | Controls |
| --- | --- | --- |
| CG-SENSE | MRIReco parallel encoding with normalized sensitivity maps and an L2 penalty | Maximum iterations, L2 weight and relative normal residual tolerance |
| CS-TV | MRIReco parallel encoding and 3D total variation with ADMM | Outer iterations, TV weight, CG steps, TV steps, rho, relative, absolute and inner tolerances |
| Calibrated RSS | Weighted adjoint per virtual coil followed by root sum of squares | Coil basis, density, encoding and optional B0. Maps are available for inspection and do not enter the RSS sum. |

The solver uses MRIReco's measurement-based regularization normalization. The reported effective weight can differ from the input. CG-SENSE reports the normal residual relative to its initial value, including step zero. CS-TV reports primal and dual residuals. Reaching the iteration limit does not demonstrate convergence.

## Calibration and memory

### Full receivers in blocks

For a large single Cartesian volume, select **CG-SENSE** or **CS-TV** and keep **Retained channels** equal to the recorded count. If the stack would exceed the resident memory estimate, the form selects the full count and reports **one coil at a time**. Choose a valid smaller rank to request compression explicitly. Prewhitening, B₀ correction, series reconstruction and non-Cartesian encoding still require a rank within the original resident budget.

The worker stores the maps on the host, normalizes their power across all receivers and transfers one map at a time. It accumulates the masked adjoint and normal operator for one common image. It uses MRIReco's FFT operator and CGNR or ADMM solver. Measurement normalization is evaluated on the weighted samples before applying the adjoint. No coil subset is solved independently. The reported 100% means no compression was applied. It does not guarantee convergence or compensate for missing k-space. Full maps require more host RAM, disk space and transfers.

Run `test/streamed.jl` in the UI test environment with `MRIUI_TEST_CUDA=1` to compare the complex output, effective weight and maps with a conventional full-rank solve on the same partially sampled grid.


The worker uses the direct complex coil images from exactly the selected group. For matching MRD noise it checks measurement identity, active channel mask, dwell, sample count and covariance conditioning. See the [shared coil basis and parity checks](test/calibration-validation.md#r04-shared-coil-basis) for the MRIReco covariance convention. The optional prewhitening transform is the inverse square root of the centered noise covariance. It operates on the right of a samples-by-coils matrix. If no matching noise is available the option is disabled or the job fails validation. Siemens direct previews and guided data do not provide measured noise for this control.

Compression uses the leading right singular vectors of the channel Gram matrix after optional whitening. The same basis transforms the measured samples and calibration images. Retained energy is the fraction of squared calibration signal preserved in this basis. A virtual channel can mix several physical receivers.

Use zero smoothing passes for voxelwise normalization, or up to eight separable smoothing passes with replicated boundaries along all three axes. Each pass uses the weights 1/4, 1/2, 1/4. Divide by local RSS and set low-support voxels to zero. The threshold is a fraction of peak smoothed RSS. The nonzero maps have unit summed squared magnitude. These self-calibrated maps can inherit object phase, motion and undersampling artifacts. The 2D ESPIRiT workflow does not provide registered 3D maps.

The planner bounds the original stack at 160 million complex channel voxels. It estimates grid workspaces, retained maps, operator buffers and solver vectors with a 5 GiB working budget. Host storage, compilation and allocator overhead require additional memory. For unsupported streaming configurations, choose a smaller rank within the displayed limit. The worker checks free GPU memory and retries on CPU if the CUDA path fails. It keeps the same acquisition, rank, correction and solver controls.

## Sampling

- Cartesian data use the encoded 3D FFT grid. For partial Siemens previews, only acquired samples contribute to the residual. Missing lines and truncated readout ends receive zero weight. A measured sample with value zero still participates.
- Radial volumes default to integrated spherical shell weights. Iterative density is an alternative. Stacks of spirals and full 3D windings use iterative density. Choose 1–20 iterations. Density estimation uses the MRIBase NFFT plan with kernel parameter 2 and oversampling 2. The reconstruction NUFFT has separate oversampling and kernel controls. Its defaults are 2 and 3.
- Iterative reconstruction applies square-root density to the model and measurements. The direct adjoint applies full density once. Guided runs regenerate the original synthetic measurements with the selected noise seed. For the radial lab, use the center sample at index 32 for full spokes or zero for center-out data. The spiral lab starts at sample zero. Changing the reconstruction kernel does not change the simulated acquisition.

## Optional B0

Use a registered field in the selected acquisition grid with verified uniform ADC dwell. For an ambiguous or incomplete Siemens Cartesian readout, correction remains disabled. The guided 3D labs use 2 µs dwell. Enter the zero-based echo position within one readout. Fractional positions are allowed. Set frequency units, sign and multiplier explicitly. The model uses `exp(-(rate + i · omega) · t)` with time in seconds relative to that echo. Hz values are multiplied by 2π. Rate is in inverse seconds. Multipliers affect frequency only.

Uniform fields use exact sample modulation. For a spatial map choose a local CSV no larger than 7 MiB, confirm registration and use this layout for a 16 × 12 × 8 grid

```text
16,12,8,XYZ,Hz,1/s
0,0,0,32.5,0
1,0,0,32.4,0
```

Continue with every voxel in zero-based X-fastest order, then Y, then Z. The first line must match the encoded grid and selected units exactly. There is no interpolation or implicit reorientation. Registration and scanner polarity need independent verification.

The [field-correction adapter](test/field-validation.md#recoplan-integration) uses the multiCoil plan for compatible single-volume iterative runs. The 3D adapter pairs a time expansion and its conjugate adjoint around MRIReco's encoding operators. It chooses the smallest order up to ten satisfying the selected tail bound. Spatial maps require the maximum product of complex rate magnitude and absolute readout time to be at most one. Uniform fields permit up to eight. The worker rejects unsupported corrections. A device retry preserves the correction.

## Reproduce the checks

Run from the repository root

```sh
julia --project=MRIRecoUI MRIRecoUI/test/volume_controls.jl
julia --project=MRIRecoUI MRIRecoUI/test/volume_solver.jl
```

Set `MRIUI_TEST_CUDA=1` before the second command for CPU versus CUDA tests with scalar indexing disabled. The numerical fixtures exercise Cartesian and non-Cartesian operators, adjointness, known point modulation, masking, whitening, compression, map normalization, CG-SENSE, CS-TV and RSS. For the optional Chromium check set `MRIUI_WORKSPACE=1`, `MRIUI_MPR=1` and `MRIUI_V08=1` before running `node MRIRecoUI/test/browser.cjs`.
