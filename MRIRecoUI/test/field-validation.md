# Field correction and solver controls

## What the controls mean

The signal factor is `exp(−(R₂* + iω)t)` with `t = (sample − echo) × dwell × 10⁻⁶` seconds. When verified ADC timestamps are available, each readout uses its own timestamps in seconds. The worker checks the sample count, finite values, increasing time within each readout and agreement with dwell. It interpolates the time at a fractional echo position before subtracting that time from every sample in the profile. Otherwise the worker uses the verified uniform dwell. Echo is a zero-based sample position. For Hz input, ω is the signed, scaled frequency multiplied by 2π. For rad/s the conversion factor is one. Inverting the sign changes only the frequency. The direct path applies the conjugate signal model in a density-weighted adjoint before combining channel magnitudes. The iterative paths use the forward model and its adjoint. R₂* is an input during readout. The direct adjoint does not undo signal decay.

| Control | Default | Valid range |
| --- | --- | --- |
| Field source | Off | Off, uniform or registered CSV |
| Frequency sign and scale | +1 and 1 | ±1 and a multiplier above 0 through 10 |
| Effective frequency | 0 Hz | −5,000 to +5,000 Hz |
| R₂* | 0 /s | 0–2,000 /s |
| Echo position | Blank for real data | 0 through samples minus one |
| Relative tolerance | 1e-5 | 1e-8 to 0.1 |
| ADMM penalty | 0.1 | 1e-6 to 100 |
| ADMM absolute tolerance | 0 | 0 to 0.1 |
| Inner CG tolerance | 1e-5 | 1e-8 to 0.1 |

See [CG-SENSE](sense-validation.md) and [CS-TV](tv-validation.md) for the other solver controls. The input dwell must be positive, consistent and at most 1,000 µs. Cartesian groups with reversed readouts are blocked for correction. Multichannel practice uses an explicitly simulated 10 µs dwell. Never use a placeholder timing value for scanner correction. The software cannot distinguish a plausible but fabricated positive dwell from a measured one. Confirm the timing against the protocol, including a common echo position for all profiles. Do not use pre-corrected signal or a field map from another geometry.

## CSV layout

Use an unquoted comma-separated file up to 8,000,000 bytes with decimal points. The first line declares the width, height, displayed directions, frequency unit and rate unit. Each following row contains zero-based x, zero-based y, frequency and R₂*. X changes fastest. A 2 × 2 format example follows.

```csv
2,2,X-right,Y-down,Hz,1/s
0,0,-12,0
1,0,0,0
0,1,5,0
1,1,10,0
```

The preview displays input frequency before scaling. Red indicates positive and blue indicates negative values. Julia checks the coordinates, header, shape and numerical limits again. Registration is an explicit operator confirmation. No registration algorithm runs. Only the controlling tab can submit the model. The local worker receives map values through standard input. Comparison pins contain aggregate settings and images, so paired viewers can see the results. Keep the original CSV privately for replay. Reloading the tab clears the local file choice.

## RecoPlan integration

Use **B₀ / RSS** to compare against the original RSS. In **CG-SENSE** or **CS-TV**, expand **B₀ and R₂* correction**, select a uniform field or registered CSV, verify the frequency unit, sign, timing and geometry, then confirm and run. Review the device, operator and solver route beside the result. A field with the wrong sign can increase distortion. The worker cannot determine registration or sign from a map alone.

The integrated worker resolves a new bundled multiCoil plan for each eligible single-group iterative solve. Its encoding, calibrated sensitivities, sample weights and solver settings follow [the iterative plan contract](../iterative-plans.md). Spatial CPU planes bind the map through `correctionMap` for iterative reconstruction and `cmap` for the direct plan. Both adapters check the resolved map and pass it to MRIReco encoding operators with explicit segmentation parameters. The preset alone cannot set those two parameters. The direct adapter accumulates RSS one channel at a time. Standalone installations without RecoPlan retain the same operators.

The exact and series paths build the underlying operator without a second correction map. A constant field multiplies the forward model once and the adjoint uses the complex conjugate. The measured signal receives only its sampling weights. Spatial volumes and CUDA use a paired expansion around the original device operator. A failed GPU run can restart on CPU with the same field. The result distinguishes a spatial expansion limit from a general device retry. A failed correction never returns a silently uncorrected image.

## Numerical paths

- Zero fields use the uncorrected operator. A spatially constant field uses exact sample modulation. This avoids the zero-bandwidth case of the native field expansion.
- Spatial 2D CPU runs supply `correctionMap` to MRIReco's simple or parallel encoding operator. The direct adapter uses the same lower-level operator as the high-level `cmap` path. Native time segmentation uses α = 1.75 and m = 3.
- An earlier MRIOperators 0.4.3 segmented CUDA check produced nonfinite pixels. A later single-point probe returned finite values on this checkout. That probe covers only one grid and field. The CUDA path instead composes the existing MRIReco device operator with the series for the exponential and its matching adjoint. The relative time and field factors are scaled separately. The first order k from 1 to 10 satisfying `exp(b) × b^(k+1) / (k+1)! < 1e-7` is used, where b is the maximum field magnitude times the maximum absolute sample time. This is a scalar series truncation bound, not an image error bound.
- For spatial 2D fields with b above 1 the worker retries with CPU segmentation. Spatial 3D fields above 1 are rejected on both devices. The 3D series uses the selected error tolerance. Fields with b above 8 are rejected. Radial spatial encoding applies the circular support in both directions. Density calculation and the channel basis are inherited from the uncorrected preparation.
- The comparison table records device, field operator, input convention, effective ranges, timing, tolerances and ADMM penalty. The display window does not change solver inputs.

## R06 verification

Run these commands in PowerShell from the repository root with the CUDA environment configured. Set the two GPU flags to 0 to run CPU only.

```powershell
$env:MRIRECOUI_INTEGRATED = "1"
$env:MRIUI_TEST_GPU = "1"
$env:MRIUI_TEST_CUDA = "1"
julia --startup-file=no --project=. MRIRecoUI/test/field.jl
julia --startup-file=no --project=. MRIRecoUI/test/field_parity.jl
julia --startup-file=no --project=. MRIRecoUI/test/volume_solver.jl
julia --startup-file=no --project=. MRIRecoUI/test/field_probe.jl
Remove-Item Env:MRIRECOUI_INTEGRATED, Env:MRIUI_TEST_GPU, Env:MRIUI_TEST_CUDA
```

The probe reports the installed segmented operator's complex point response and adjoint error with default and tuned settings. It is diagnostic only. The regression tests independently check positive and negative modulation, zero-field identity, spatial prediction, adjoint consistency, circular support, fractional echo timing and unsupported bounds. The synthetic inputs do not establish scanner field accuracy.

## Original M15 results

The regression suite passed 762 checks on Julia 1.10.14 and 762 on Julia 1.13.5. The focused suite with CUDA passed 30 checks on a GeForce RTX 4060. Chromium passed the full workflow on both runtimes. The separate field workflow verified the CSV template round trip, registration gate, corrected RSS, uniform CG-SENSE, ADMM overrides and comparison table.

## Reproduce the checks

Run `julia --project=MRIRecoUI MRIRecoUI/test/field.jl`. Set `MRIUI_TEST_GPU=1` for CUDA comparisons. Run `julia --project=MRIRecoUI MRIRecoUI/test/runtests.jl` for the regression suite. With Chromium and playwright-core configured, set `MRIUI_FIELD=1` and run `node MRIRecoUI/test/browser.cjs` for the focused browser workflow.

The synthetic test applies an independent one-pixel phase ramp to measured Fourier samples. The matching sign recovers the reference and the inverted sign fails that comparison. Additional cases cover zero fields, coordinate order, malformed inputs, missing timing, echo limits, spatial maps and CPU/CUDA agreement. Local scanner checks use synthetic fields on real signal. They establish implementation agreement only. A registered field measurement is needed to assess correction quality on an acquisition.
