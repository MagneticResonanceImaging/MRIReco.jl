# CG-SENSE validation

Run from the repository root after setting up MRIRecoUI. The default checks use generated data and need no scanner files.

```sh
julia --project=MRIRecoUI MRIRecoUI/test/sense.jl
julia --project=MRIRecoUI MRIRecoUI/test/runtests.jl
```

Set the environment variable `MRIUI_TEST_GPU=1` before running the first command to exercise CUDA on supported hardware with the optional CUDA environment installed.

## Numerical reference

The local M13 validation run passed 710 checks on each of Julia 1.10.14 and 1.13.5, including 33 CG-SENSE checks. Both browser runs passed on Chromium 159. The separate CUDA run passed 35 checks on Julia 1.13.5 with a GeForce RTX 4060.

The test compares the entire complex plane against `MRIReco.reconstruction` with `multiCoil`, CGNR, L2 regularization, measurement-based normalization and a relative tolerance of 1e-5. It applies no phase alignment, fitting or display scaling.

| Fixture | CPU vs native relative tolerance | CUDA vs CPU relative tolerance |
| --- | ---: | ---: |
| Four-channel Cartesian, 32 × 24 | 2e-5 | 2e-5 |
| Nonuniform center-out, 30 spokes × 16 samples | 2e-4 | 1e-3 |

The Cartesian test also checks recovery with zero penalty. The radial fixture exercises the iteration cap and circular shutter. It tests numerical agreement with a prescribed signal, not image quality. Invalid map size, missing signal support, invalid settings and a blocked trajectory must fail.

## How to interpret a run

- Cartesian input uses a centered forward FFT of the full complex coil planes. If ESPIRiT used whitening or channel compression, the solver uses the matching transformed images and maps. The displayed RSS is never used as k-space.
- Radial input requires the original ordered signal and coordinates. The worker reads the selected MRD or Siemens measurement again and checks the source and trajectory before accepting the result. A nominal companion remains nominal. This workflow does not estimate gradient delays.
- The explicit coil-image estimate smooths each complex coil plane four times and divides by the smoothed RSS above 1% of its peak. Outside that support the maps are zero. Compare against RSS and inspect artifacts before interpreting changes.
- The history starts at step zero and reports the norm of the normal-equation residual relative to its initial norm. It is not an image error estimate. The effective L2 weight depends on the measured signal. Record it with the requested weight, device and stopping reason.
- CUDA runs the supported numerical operators. Local file parsing, process management, final radial masking and display preparation remain on the host. **Solve** measures the solver call including callbacks. **Total** includes worker startup, compilation, input preparation and any CPU retry.

## Browser and session checks

The browser suite in `browser.cjs` uses multichannel practice with ESPIRiT. It checks parameter validation, execution, effective settings, phase display, settings reuse and comparison. Session tests cover controller permissions, stale requests, clearing a result, preserving RSS and cancellation on dismissal.

For a private scanner check, keep the acquisition, maps and coordinates fixed. Run both backends and the native reference on that same input. Compare `norm(output - reference) / norm(reference)` before rendering. Separately open the acquisition in the browser, reconstruct RSS, select the map source and check **Compare results**. Keep all inputs, screenshots and case logs outside version control.
