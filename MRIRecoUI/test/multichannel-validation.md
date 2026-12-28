# Cartesian multichannel MRD validation

## Reproduce the tests

Use the [package setup](../README.md) from the repository root and run the following commands. The browser suite uses Playwright Core and the local executable specified by `CHROME`. Set `JULIA` and `MRIUI_PROJECT` for a separate Julia environment.

```sh
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/runtests.jl
node MRIRecoUI/test/browser.cjs
```

| Julia | Regression assertions | F02 assertions | Largest absolute RSS error | Chromium 159.0.8154.113 |
| --- | --- | --- | --- | --- |
| 1.13.5 | 371/371 | 71/71 | 2.88e-7 | Passed |
| 1.10.14 | 371/371 | 71/71 | 2.88e-7 | Passed |

The F02 test set took 56.0 seconds and 55.0 seconds respectively, including Julia compilation and worker startup. The Julia 1.10 browser run emitted idle HTTP connection warnings and completed the workflow.

## Numerical reference

[The fixture](multichannel_fixture.jl) generates a known complex image for each signal column. The object is asymmetric and varies with channel and depth. A centered forward FFT produces k-space. Records are written in reverse phase and partition order with alternating reversed readouts and asymmetric sample padding. The declared receiver count deliberately differs from the signal matrix. The requested reconstruction width is smaller than the encoded grid.

[The tests](multichannel.jl) reopen the HDF5 bytes, prepare profiles and reconstruct on the encoded grid with MRIReco CPU direct. They compare each complex array with the input object and the combined magnitude with the square root of summed squared magnitudes evaluated in Float64 on the original object. Both maximum absolute errors must be below 2e-6. Test cases include 32 by 24 planes with 2, 15 and 21 channels, a four-partition single-channel volume and a five-partition two-channel volume.

A separate interactive run loaded a synthetic 96 by 80 by 6 MRD with eight channels and 480 readouts. The maximum absolute RSS error was 2.98e-7. No patient acquisition was used. These checks establish numerical agreement on the specified inputs. They do not establish anatomical orientation, diagnostic quality or support for partial Fourier scans.

## Viewer and rejection checks

The server keeps the RSS stack first, then one complex stack per channel in file order. Only the requested display plane is sent to each paired tab. The viewer uses one group-wide RSS peak. It enables phase for individual complex images and rejects phase requests for every RSS plane. Reset selects the lower middle slice for even depths and the center for odd depths.

The browser test checks known pixel brightness on different slices, changes between RSS and channel phase, preserves the slice across switches, checks the navigation boundary, resets the view and returns to practice. The Julia suite checks changed column counts, inconsistent masks, incomplete Cartesian coverage, invalid plane requests, memory rejection and cleanup.

## Generate an example locally

Use an empty private directory as the approved input root. From a Julia session started with `julia --project=MRIRecoUI` at the repository root, run the following once. The output is a synthetic five-slice two-channel MRD.

```julia
using MRIRecoUI
MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI), "src", "mrd_reader.jl"))
include("MRIRecoUI/test/multichannel_fixture.jl")
folder = mktempdir()
multichannel_fixture(joinpath(folder, "volume.mrd"));
server = serve(input_root=folder)
```

Choose **Reconstruct my MRD**, select the numbered file, then choose **Load and inspect**, **Prepare profiles** and **Reconstruct with RSS**. Use **Channel** to inspect the recorded columns. Close the server with `close(server)` before leaving Julia.
