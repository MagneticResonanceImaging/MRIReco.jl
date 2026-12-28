# Reconstruct a 3D echo series

Use **Reconstruction → Select file** with one multichannel MRD (.mrd, .h5 or .hdf5) containing 3D volumes under distinct contrast counters. The original single-volume path remains the default. The series selector appears when at least two candidate contrasts share the selected slice, repetition, channel count and supported encoding family.

1. Prepare and reconstruct a reference group with good signal. This group supplies the shared coil sensitivity maps and optional compression basis. Review the reference RSS and maps.
2. Open **Advanced 3D reconstruction → 3D echoes**. Start with **Independent CG-SENSE**.
3. Match each contrast counter to its measured TE in milliseconds. For example, enter 4 for contrast 0 and 1 for contrast 1 if those are their actual echo times. The order preview should show contrast 1 at 1 ms followed by contrast 0 at 4 ms. Editing a TE clears confirmation. The viewer follows that order. Include the reference. Leave unrelated contrasts blank. Supply 2–8 distinct times from 0.000001 to 10,000 ms, separated by at least 0.000001 ms. Never substitute inversion time (TI) for TE. MRD contrast indices alone do not establish echo time.
4. Verify channel order, common receiver scaling, spatial alignment and TE correspondence. Check the memory estimate. Adjust retained channels, smoothing, support cutoff, iteration cap, absolute L2 weight and relative tolerance. For non-Cartesian data review density and NUFFT settings.
5. Run and choose **Compare in 3D viewer**. Use **Echo** to switch times at the same crosshair and window. RSS and individual channels refer to the selected reference acquisition. Sensitivity maps are shared. The reconstructed series uses one peak over all echoes. No separate per-echo normalization is applied.
6. Record the independent results before rerunning with **Joint CG-SENSE**. Each run replaces the previous advanced preview. Start with a small temporal coupling and check how amplitudes change. Strong coupling can flatten decay or mix motion and phase differences across echoes. A shared display scale alone does not correct scanner gain changes.

## Temporal basis and bins

In **Joint CG-SENSE**, choose a basis after reviewing the sorted TE list. The same choices apply to [2D UTE folders](echo-series.md).

| Choice | What it assumes |
| --- | --- |
| Full | One complex image per TE. Positive β penalizes adjacent differences. |
| Polynomial in TE | Rank must be at least one and below the number of echoes. Rank 1 shares a constant complex image. Rank 2 permits a linear change. The basis uses QR on powers of measured TE scaled to the interval [-1, 1]. Ill-conditioned bases are rejected. |
| Contiguous TE bins | Enter one integer per sorted TE, for example `1,1,2,2`. Start at 1, repeat or advance by one, and merge at least one pair. Each bin shares one complex image. Missing, reversed and mixed bin labels are invalid. |

Reduced models permit β = 0 because the basis itself couples echoes. The solver uses MRIReco’s `SubspaceOp` with orthonormal columns, including normalized bin indicators. It solves for coefficients and expands them to one image per original TE. The forward model retains every echo’s samples and weights. The temporal penalty acts on expanded images. No relaxation model or time constant is estimated. Binning here groups complete echoes, without respiratory or cardiac gating.

## Reconstruction model

Each echo retains its own measurements and sampling weights. The encoding can run as a single block or as one operator per echo. Fully sampled Cartesian groups and supported radial or spiral MRD groups use their respective V08 readers. The full complex echo basis retains one free volume per TE. CGNR minimizes

    sum_i ||A_i x_i - b_i||² + λ sum_i ||x_i||²
      + β sum_i (mean_gap / gap_i) ||x_(i+1) - x_i||²

The gaps are adjacent TE differences in ascending order. Independent mode uses separate solves with β = 0. Joint mode stacks all encodings and the weighted first differences in one linear operator. Full-basis coupling ranges from 1e-8 to 1. Reduced bases also allow zero. Series L2 weights are absolute to avoid signal-dependent normalization across echoes. The single-volume solver retains its existing normalization. CUDA is attempted first when available. Check the reported device and stopping criterion.

## Choosing a reconstruction

**Independent CG-SENSE** solves each echo to its own stopping criterion. Choose it first when comparing relative amplitudes. The reference determines a single sensitivity basis for the series. A change to the reference can affect every echo through calibration. With fixed maps and settings, changing one input leaves the other independent outputs unchanged.

**Joint CG-SENSE** adds a penalty between adjacent complex volumes in TE order. Larger penalties favor similar volumes. The display scale does not remove this effect. Use the independent result as a reference and inspect short and long echoes before choosing a penalty. Select Independent to remove both temporal constraints and the penalty.

The result reports the execution route. With RecoPlan, joint fully sampled Cartesian volumes use the bundled `multiCoilMultiEcho` encoding and CGNR factory. Shared Cartesian weights apply equally to every echo and channel. Masked or non-Cartesian groups use the `multiCoil` plan per echo so each block keeps its own sample count, mask and trajectory. Independent solves also use per-echo encoding. The UI adds the TE-dependent differences to the joint model. Both routes use absolute L2 regularization and the existing solver callbacks. Engines without the plan API retain the MRIReco operator route.

## What the other presets do

- `multiEcho` returns separate coil images for each contrast. It does not combine coils with sensitivity maps.
- `multiCoilMultiEcho` combines coils. A plain L2 term on a full basis does not enforce a temporal relationship. The joint option adds that relationship explicitly.
- `multiCoilMultiEchoSubspace` returns coefficients. The test expands them through a known rank-one basis to check coupling. This deliberately restrictive basis averages the test echoes and would distort a varying signal. The browser composes the subspace operator with the weighted echo encoding to preserve the TE penalty and unequal sampling. It displays one expanded complex volume per TE.

## Limits

The worker checks measurement identity, channel masks, geometry and available pose metadata. When pose is absent, alignment must be verified externally. This workflow assumes aligned acquisitions and performs no registration, relaxation fitting or tissue analysis. It does not combine separate Siemens files or separate MRDs. B0 and prewhitening remain single-volume options. A 5 GiB planning limit applies. See [3D projects and export](volume-projects.md) to save complex echo volumes and maps.

## Verification

From the repository root in PowerShell, exercise the three bundled presets and the production adapter with the integrated checkout. Set the CUDA flag to 0 for CPU only.

```powershell
$env:MRIRECOUI_INTEGRATED = "1"
$env:MRIUI_TEST_CUDA = "1"
julia --startup-file=no --project=. MRIRecoUI/test/echo_presets.jl
julia --startup-file=no --project=. MRIRecoUI/test/volume_echo.jl
Remove-Item Env:MRIRECOUI_INTEGRATED, Env:MRIUI_TEST_CUDA
```

The Cartesian test compares the complex series against a direct solution of the small temporal normal equations. It reverses the amplitude sequence, perturbs the middle echo with fixed maps and checks convergence to the independent limit. The preset tests use complex gains to detect changes in phase or contrast order.

For the standalone environment, run `julia --project=MRIRecoUI MRIRecoUI/test/volume_echo.jl`. Set `MRIUI_TEST_CUDA=1` to include GPU comparisons. Tests cover the complex adjoint, unequal readout counts, independent amplitudes, cross-echo perturbation and the zero-coupling limit. Run the controls and multiplanar tests for TE and viewer validation. The optional Chromium harness uses `MRIUI_WORKSPACE=1`, `MRIUI_MPR=1`, `MRIUI_V08=1` and `MRIUI_V09=1` with the browser prerequisites in the README. Add `MRIUI_M19=1` for the rank-one volume check.
