# Advanced reconstruction plans

Open **Server → Inspect installed plans** to browse the type tree of each installed MRIReco template. The browser receives type names, with no paths, acquisition values or callbacks. Standalone installations without RecoPlan show compatibility mode. Availability of a template does not imply that every source can use it.

## Configure a single multichannel plane

After a direct run, choose **CG-SENSE** or **CS-TV**. In **Solver and regularizer**, select a tested pair. Changing pairs resets the numerical controls. Check the map source again and expand **Inspect reconstruction plan**. The preview shows the intended route and the current parameters. After execution check the solver, regularizer, array storage, effective weight, device, runtime and stopping reason. A GPU failure can trigger a CPU retry with the same numerical settings.

| Pair | Example settings | Interpretation |
| --- | --- | --- |
| CGNR / L2 | 10 iterations, 0.001, relative tolerance 1e-5 | Penalizes complex image energy. Use zero for an unregularized reference. |
| ADMM / Total variation | 6 iterations, 0.002, 5 CG steps, 10 TV steps | Encourages piecewise smooth images. Check for loss of fine detail. |
| ADMM / Wavelet L1 | 6 iterations, 0.002, 5 CG steps, rho 0.1 | Penalizes Daubechies 2 coefficients. Both grid sides must be even and at least eight. The library copies vectors to host memory for each wavelet transform even when the solver and encoding use CUDA. |

ADMM uses a relative tolerance of 1e-5, inner tolerance of 1e-5 and absolute tolerance of zero by default. Edit these under **Advanced solver settings**. Both ADMM options require a positive regularizer. TV steps apply only to TV. Only the registered filter below is available for plug-and-play. Arbitrary code and uploaded operators are disabled. The 3D and joint echo forms keep their dedicated controls.

### Compare weighting and normalization

1. Run coil practice, select the reference maps and CGNR / L2. Select **Absolute** and run with sampling density. Repeat with **Uniform per sample**. Full Cartesian weights agree. Compare the two results with the same display window.
2. Repeat with verified radial data. Density compensation uses the square root of the estimated density. Uniform weighting uses one factor of 1/sqrt(nx times ny) per ADC sample. Both apply the same operator to measurements and encoding. Uniform weights may overemphasize the center of k-space.
3. Compare **Measurement based** and **Absolute** with the same maps, penalty and iteration budget. Absolute sends the specified weight unchanged. Measurement-based scaling depends on the signal. Check the effective value before comparing runs.
4. To test wavelets, select **ADMM / Wavelet L1** on an even grid. Choose **Run CS-Wavelet**. Compare against RSS and save a project. Reopening the project preserves the selected transform and weighting. Older projects retain their original defaults.

## Existing presets

## Run an iterative reconstruction

1. Open a compatible multichannel acquisition in **Reconstruction**. For a synthetic example, open **Guided practice** and choose **Explore coils**. Start with RSS and inspect the coil images.
2. Choose **CG-SENSE** or **CS-TV**. Use maps that match the recorded channel order and geometry. If you calibrated with compression or whitening, keep the matching signal and maps together. The worker does not apply a second noise transform.
3. Set the iteration limit, regularization strength and stopping controls. For CS-TV, check the ADMM penalty, inner CG steps, TV steps and inner tolerance. More TV regularization can suppress detail. Compare with RSS on the same grid and window.
4. Run the reconstruction. The result shows the actual device, execution route, iteration count, stop reason and effective weight. CUDA is preferred when available. The worker can restart on CPU after a device failure. A CPU fallback can take longer on the first run.

CG-SENSE uses CGNR with L2 regularization. The history starts at step zero and reports the relative normal residual. CS-TV uses ADMM with total variation. The history starts after the first step and reports primal and dual residuals. By default the solver uses measurement-based normalization, so the effective penalty can differ from the entered weight. Reaching the iteration limit means the solver stopped at the selected budget. Check the residuals before increasing the limit.

## Execution routes

| Label | Behavior |
| --- | --- |
| multiCoil plan | A fresh bundled MRIReco multiCoil plan supplies encoding and solver parameters. MRIRecoUI calls the solver factory and observes solve! to report progress and convergence. |
| multiCoil plan + zero-tolerance adapter | The preset requires a positive absolute tolerance when supplied. For CS-TV with zero absolute tolerance, the worker takes the validated plan settings and passes zero explicitly to MRIReco.createLinearSolver. Relative and inner tolerances remain active. |
| MRIReco operators | The installed engine lacks the plan API. The worker uses MRIReco encoding operators and its linear solver API. |

The same single-group adapter handles 2D planes and 3D volumes, including [field correction](test/field-validation.md#recoplan-integration). The [echo adapter](volume-echo.md) uses absolute L2 regularization and augments the MRIReco encoding with a TE-dependent constraint when joint reconstruction is selected. A failed plan build does not trigger a substitution with another solver. The UI loads the preset from the active MRIReco package and checks the resolved grid, array type, maps, regularizer and solver settings. The full preset entry point does not expose the live solver callback.

## Sampling and device conventions

For an N-by-C signal, use N real, finite, nonnegative square-root density weights with at least one positive entry. Repeat them across C channels exactly once on both the forward model and the measurements. A zero entry masks a sample. The standard plan supplies CPU density and Cartesian density. Non-Cartesian CUDA uses the existing device density routine. Volumes retain the reviewed mask or geometric weights and NUFFT settings. The uniform and custom multichannel presets in the tested checkout count all N × C entries. The UI supplies a verified sample vector for uniform weighting and bypasses those two preset factories. No arbitrary weights can be uploaded through this control.

## Reproduce the checks

Run from the repository root in PowerShell. The first command checks the standalone environment. The remaining commands exercise the integrated checkout. Set MRIUI_TEST_CUDA to 0 for CPU only. The CUDA checks require the configured GPU environment.

```powershell
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/iterative_plan.jl
$env:MRIRECOUI_INTEGRATED = "1"
$env:MRIUI_TEST_CUDA = "1"
julia --startup-file=no --project=. MRIRecoUI/test/plan_options.jl
julia --startup-file=no --project=. MRIRecoUI/test/advanced_plans.jl
julia --startup-file=no --project=. MRIRecoUI/test/iterative_plan.jl
julia --startup-file=no --project=. MRIRecoUI/test/iterative_volume.jl
Remove-Item Env:MRIRECOUI_INTEGRATED, Env:MRIUI_TEST_CUDA
```

The fixtures compare complex arrays without display scaling or phase alignment. They check rectangular channel matrices, masked samples, radial ADC order, explicit XYZ coordinates, callbacks, effective penalties and stopping behavior. The 2D CPU cases also compare the complete native reconstruction where the preset accepts the requested tolerance. The zero-absolute-tolerance case uses the previous operator path as its reference. The optional Chromium test uses MRIUI_M20=1 with test/browser.cjs for mobile wavelet controls, project capture and replay. Use MRIUI_TV_REPLAY=1 separately to check TV history. Set MRIUI_INSPECT=1 in a separate run for the integrated template browser.

## Experimental registered plug-and-play prior

Choose **ADMM / Plug-and-play** on a single multichannel plane. Start with six iterations, five inner CG steps, weight 0.002 and rho 0.1. The UI uses absolute regularization and rejects weights above twice rho. Keep RSS available for comparison. Large weights can blur edges.

The registered neighbor_v1 filter retains half of each interior pixel and adds one eighth of each of its four neighbors. A missing neighbor contributes the center value. The native RegularizedLeastSquares PnP operator mixes this filtered image with the input using weight divided by twice rho, separately for real and imaginary components. No trained model, extra package or downloaded weights are needed. The registry accepts no executable user input. The project stores the pnp option for this fixed filter. CUDA and CPU use the same stencil.
