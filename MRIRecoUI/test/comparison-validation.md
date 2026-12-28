# M11 · Compare reconstructed images

## Try it with your own data

1. Reconstruct a file. Select a channel or RSS and choose magnitude or phase where available. **Pin as A** retains the current representation and the whole reconstructed stack. It also records whether the display was cropped.
2. Select another channel, or return to reconstruction and run another supported acquisition. Choose **Pin as B**. A third view fits in **Pin as C** if the memory budget allows.
3. Open **Compare** in the header. The panels start on A’s slice for matching grids. Set the slice in any panel to move all linked panels. Turn off **Link slices** for independent browsing. Identical indices across different acquisitions do not establish anatomical alignment.
4. With **Link window** on, center and width use a common reference across compatible units. Magnitude uses the largest display reference in the set. Sensitivity uses one and phase spans −π to π. Turn it off for independent ranges. The values below each panel show the actual display limits. Changing the display never modifies the arrays.
5. Review the highlighted rows in **Effective settings**. Select **A − B** or **A − C** to display an absolute difference. Its own black-to-white scale runs from zero to the reported peak. The comparison device is reported separately from each reconstruction device.
6. Remove individual pins or choose **Clear pins**. Remaining results move left. Closing the panel keeps pins, but resets its temporary display controls. Only the controlling tab changes pins. Other paired tabs may inspect them with independent display settings.

For a first exercise, reconstruct the practice phantom, pin it twice and check for a black difference image with a zero peak. Unlink the slices and pick different indices to see why subtraction is blocked. In coil practice, compare the estimated and reference sensitivity magnitude for the same channel. Comparing two receiver magnitudes shows variation in signal, not a measure of reconstruction quality.

## What is compared

Julia retains references to the original ComplexF32 results, capped at three pins and 192 MiB of distinct volume buffers per server. Two views of one result share a buffer. Requests beyond the cap are rejected without evicting any result. Removing the last reference makes a buffer eligible for collection once the active viewer and any outstanding requests release it. Closing the server clears the pins. Pinning never writes to an input or creates a file.

The server checks the acquisition identity and revision, trajectory companion revision, group or measurement, grid, encoded axes, crop, slice and representation before subtraction. The current viewer keeps the encoded axes. It does not register images or infer matching anatomy from matrix dimensions. Different files, including a native scan and its separately saved MRD, can be viewed side by side but cannot be subtracted. RSS cannot be subtracted from a single channel. Phase comparisons require a common receiver and the same image or map type. Magnitude signal and sensitivity are separate units.

The magnitude map uses the absolute difference of magnitudes before windowing. Phase uses the shortest angular distance in radians, masking pixels at or below 10⁻⁵ of either display reference. Masked pixels appear black. Center crop excludes hidden borders from the reported peak. This is a display comparison, not a quantitative fit or a ground-truth error map.

The optional CUDA worker starts on the second pin after successful device detection. It operates on the requested pair of complex planes. CPU is used if CUDA is unavailable or the worker fails. Julia checks compatibility, selects slices, calculates display ranges and encodes 16-bit tiles on the host. The browser receives sanitized settings and requested display tiles. No path, source stamp or complex volume is sent to the comparison panel.

## Validation

Run from the repository root with the environments described in the [README](../README.md).

```sh
julia --project=MRIRecoUI MRIRecoUI/test/comparison.jl
julia --project=MRIRecoUI MRIRecoUI/test/runtests.jl
```

For the device comparison on an NVIDIA machine, set `MRIUI_TEST_GPU=1` before running the standalone comparison test. This requires CUDA execution and checks both magnitude and phase against CPU with absolute tolerance 1e-6. The standard suite uses CPU. The Chromium workflow in `browser.cjs` exercises pins, linked controls, independent slices, incompatible representations and clearing the board after leaving a reconstruction.

## Local validation record

The full Julia suites passed on 1.10.14 and 1.13.5 with the initial 28 M11 assertions. After adding the phase-type guard and source-preservation tests, the standalone M11 suite passed 37 assertions per runtime. The hardware run on Julia 1.13.5 with a GeForce RTX 4060 passed 41 assertions including CPU versus CUDA checks. Chromium 159 passed the comparison workflow on both runtimes.
