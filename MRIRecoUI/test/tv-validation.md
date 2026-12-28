# CS-TV validation

Run the focused suite from the repository root with `julia --project=MRIRecoUI MRIRecoUI/test/tv.jl`. Set `MRIUI_TEST_GPU=1` for the additional CUDA comparisons after installing the optional CUDA environment. Run `julia --project=MRIRecoUI MRIRecoUI/test/runtests.jl` for the CPU regression suite.

For browser coverage, install `playwright-core` in the test environment, set `CHROME` to your Chromium executable and run `node MRIRecoUI/test/browser.cjs`. With `MRIUI_TV_REPLAY=1`, the same command runs a focused two-weight experiment and a 360-pixel-wide panel check instead of the full browser suite.

## Local results

Julia 1.10.14 and 1.13.5 each passed 737 regression checks including 27 CS-TV checks. The first 1.10.14 run lost an idle WebSocket during radial worker compilation. The regression test now polls for status while waiting, and the complete rerun passed. The focused CUDA suite passed 29 checks on Julia 1.13.5 with a GeForce RTX 4060. Both Chromium 159 integration runs and the separate two-weight replay and narrow-screen check passed.

## Reconstruction contract

Start from one multichannel 2D group accepted by the direct viewer. Both iterative methods use the same encoding, density weighting, map choices and circular shutter. The solver uses the original radial samples in acquisition order or a centered forward FFT of fully sampled Cartesian coil images. A calibrated Cartesian experiment must use the maps and images from the same channel transformation. The TV penalty acts on the combined complex image in two spatial dimensions.

| Setting | Default | Accepted range |
| --- | ---: | --- |
| ADMM outer iterations | 6 | 2–20 |
| TV strength | 0.002 | Greater than 0 through 1 |
| Maximum CG steps per outer iteration | 5 | 1–20 |
| TV proximal steps per outer iteration | 10 | 1–50 |

The reference in [tv.jl](tv.jl) calls `MRIReco.reconstruction` with `multiCoil`, `ADMM` and `TVRegularization`. Measurement-based normalization scales the requested weight. The displayed effective TV parameter is the normalized regularization coefficient. ADMM uses a fixed penalty of 0.1, zero absolute tolerance, relative tolerance 1e-5 and an inner CG tolerance of 1e-5. Each history entry contains the absolute primal and dual residual norms after one outer iteration. The native convergence test scales the thresholds separately. A small absolute number alone does not establish convergence.

The worker tries CUDA first when available and retries on CPU if the CUDA attempt fails. File checks, process management, radial masking and rendering still involve the host. Solve time includes iteration callbacks. Total time also includes process startup, compilation, input preparation and retries.

## Acceptance checks

- Compare the full complex output without rescaling or alignment. The four-channel Cartesian fixture uses relative tolerance 2e-5 against the native reference and against CUDA. The nonuniform radial fixture uses 2e-4 against native and 1e-3 for CUDA versus CPU.
- Hold the data, maps and iteration counts fixed. Raise TV strength from 0.002 to 0.02. Check that summed absolute spatial differences decrease on the practice fixture, then reproduce the first output by restoring the original strength. This tests the control and does not establish a universally optimal weight.
- Reject invalid limits, nonfinite strengths, guest submissions and stale revisions. Run CG-SENSE then CS-TV and check that the original RSS, CG-SENSE and CS-TV are pinned in order. Each pin retains its own reconstruction settings.
- In Chromium, use the same ESPIRiT calibration for both iterative methods. Verify the invalid-step warning, preset restoration, result canvas, effective TV coefficient, settings reuse and three occupied slots. For a manual replay test, run CS-TV twice with different weights, choose **Restore previous settings**, verify all four controls and rerun.
- For local scanner checks, compare each acquisition separately against the native reference using identical maps, trajectory and channel order. Record the actual device and stop reason. Do not interpret a partial 3D acquisition as independent 2D planes. Keep all private inputs and outputs outside the repository history.
