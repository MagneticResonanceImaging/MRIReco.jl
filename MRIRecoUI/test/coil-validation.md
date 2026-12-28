# Receiver coil validation

Run from the repository root after installing the UI dependencies. The browser test uses Playwright Core and a locally installed Chrome executable selected by `CHROME`. Use `JULIA` and `MRIUI_PROJECT` to select a separate Julia installation and environment when needed.

```sh
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/runtests.jl
node MRIRecoUI/test/browser.cjs
```

## Validation record

| Julia | Existing assertions | Coil assertions | Chromium 159.0.8154.113 |
| --- | --- | --- | --- |
| 1.13.5 | 306/306 | 65/65 | Passed |
| 1.10.14 | 306/306 | 65/65 | Passed |

Both runs stayed below 2e-7 maximum absolute complex error and 1.3e-7 relative L2 error. The older HTTP stack reported idle socket timeouts during the browser suite. The browser completed the full workflow.

## Scientific checks

The [coil suite](coils.jl) creates rectangular 32 by 24 Cartesian acquisitions with 1, 2, 15 and 21 complex columns. The reference computes a centered inverse DFT with explicit Float64 matrices. Tests bound maximum absolute complex error and relative L2 error at 2e-6. RSS is checked against the independent transform, known object magnitude and a permutation of the channels.

Map checks cover finite values, unit vector norm, masked background, empty calibration, mismatched grid, reordered identifiers and swapped arrays. An HDF5 round trip exercises the actual worker, including its fixed local filename, grid and column checks. The projection check allows a common complex phase per pixel. It is specific to the known simulated receiver basis.

The session tests cover cancellation, stale messages, view bounds, rejection of RSS phase and cleanup. Chromium switches from RSS to channels 1 and 5, displays estimated and reference phase, checks the layout at 360 pixels, resets the display and verifies the original RSS pixels.

## Implementation and performance

Both test environments resolved MRIReco 0.9.2. Its direct result for a 12 by 8 two-channel input had shape `(12, 8, 1, 1, 2, 1)`. The installed package lacked the symbol-based RSS preset and `coilMapsFromDirect`. [The adapter](../src/coils.jl) checks the output dimensions before combining channels. A separate local comparison on Julia 1.13.5 used the fork's coil presets at `f0e03277` on the same eight-channel fixture. Maximum absolute differences were zero for RSS and estimated sensitivities.

On the local CPU, a separate Julia 1.13.5 run took 17.28 seconds for the first call to `Coils.reconstruct(128,128,8)` including compilation. A second call in that process took 14.8 ms and allocated 19.83 MiB cumulatively. The browser starts an isolated worker per reconstruction. Timings exclude process startup and display transfer. The 13 MiB estimate covers planned array buffers only. It is neither a measured peak nor a limit on Julia compilation.

All data in these checks are synthetic. The test does not establish performance or calibration accuracy on a scanner acquisition.
