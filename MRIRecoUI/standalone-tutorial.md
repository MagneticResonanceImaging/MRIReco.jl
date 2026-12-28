# Reconstruct k-space without a scanner file

You can start with a complex signal array. A scanner `.dat` or an existing MRD file is optional. Choose the sampling type from the acquisition protocol. The shape of the signal alone cannot distinguish a Cartesian grid from radial spokes or spiral interleaves.

| Acquisition | What to select | What else you need |
| --- | --- | --- |
| Fully sampled Cartesian | Centered complex grid | Axis order and acquisition metadata. No coordinate file. |
| Radial or UTE | Complex samples in acquisition order | One XY pair for each sample of each spoke, units and target matrix |
| Spiral out | Complex samples in acquisition order | One XY pair for each sample of each outward interleaf, units and target matrix |

The examples below use two physical channels and a 64 × 64 target. For supported 3D grids, explicit XYZ coordinates and stacks, see [Volume import](volume-import.md). For the exact file restrictions, see [Standalone k-space](kspace.md).

## ① Create three reproducible examples

From the repository root with Julia installed, run the following commands in a terminal. Use a new output directory outside your checkout.

```sh
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. MRIRecoUI/examples/standalone_kspace.jl ../kspace-demo
```

[The example script](examples/standalone_kspace.jl) generates an asymmetric synthetic object and two complex receiver images. It computes a centered Cartesian FFT and samples the Fourier transform directly at the radial and spiral coordinates. It then reloads the arrays and calls MRIReco's direct reconstruction. No measured signal is bundled.

```text
kspace-demo/
  cartesian/signal.jld2
  radial/signal.jld2
  radial/trajectory.csv
  spiral/signal.jld2
  spiral/trajectory.csv
  results/cartesian.jld2
  results/radial.jld2
  results/spiral.jld2
```

## ② Reconstruct from Julia

Start `julia --project=.` in the repository root. To use the generated files or substitute your own compatible arrays, run

```julia
include("MRIRecoUI/examples/standalone_kspace.jl")
root = abspath("../kspace-demo")

cart = reconstruct_file(joinpath(root, "cartesian", "signal.jld2"))
radial = reconstruct_file(joinpath(root, "radial", "signal.jld2");
    coordinates=joinpath(root, "radial", "trajectory.csv"),
    grid=(64,64), fov=(140.,140.,10.))
spiral = reconstruct_file(joinpath(root, "spiral", "signal.jld2");
    coordinates=joinpath(root, "spiral", "trajectory.csv"),
    grid=(64,64), fov=(140.,140.,10.))

@show size(cart) size(radial) size(spiral)
```

The helper expects a JLD2 dataset named `signal` with axes **sample × profile × channel**. A single-channel array still needs a third axis of length one. To convert an array with axes **channel × profile × sample** before saving, use `signal = permutedims(original, (3,2,1))`. Do not transpose the signal without preserving the corresponding ADC order.

For non-Cartesian data the helper reads `profile,sample,kx,ky` with one-based indices and coordinates in cycles per pixel. The first sample of profile 1 comes first. The helper returns an RSS magnitude array. Its checks compare the synthetic magnitude to the generated object using cosine similarity. The browser has a wider choice of import formats.

## ③ Open the browser and choose a signal

```julia
using MRIReco
server = MRIReco.ui(port=8080)
```

Open **Reconstruction → Select file**. Select the **signal.jld2** in the desired subfolder. The Siemens reader setting has no effect on standalone arrays. Select the complex dataset and set **2D** and **Sample / Profile / Channel** if the axes are unresolved.

| Field | Cartesian | Radial | Spiral out |
| --- | --- | --- | --- |
| Signal shape | 64 × 64 × 2 | 64 × 96 × 2 | 192 × 16 × 2 |
| Matrix X and Y | 64 × 64 from signal | 64 × 64 | 64 × 64 |
| FOV X and Y | 140 mm each | 140 mm each | 140 mm each |
| Slice thickness | 10 mm | 10 mm | 10 mm |
| Dwell | 2 µs | 2 µs | 2 µs |
| Frequency | 63860000 Hz | 63860000 Hz | 63860000 Hz |

These values describe the teaching fixtures only. For another acquisition, use its prescribed FOV, timing and frequency. If units or sample order are missing, check the exporter or protocol before confirming.

## ④ Check sampling and prepare the data

**Cartesian** · Choose **Cartesian**. The coordinate selector stays hidden. Verify that zero frequency is centered and every expected line is present. A zero-filled or undersampled matrix needs its sampling mask handled separately. Tick the confirmation and choose **Prepare MRD**.

![Cartesian axis and geometry confirmation](guide/kspace-cartesian.png)

**Radial** or **Spiral out** · Choose the corresponding sampling type and click **Select trajectory file**. Open the matching `trajectory.csv` from the same folder. Select **cycles/pixel**, **XY**, **Keep X**, **Keep Y** and keep the detected layout for these indexed files. Check that each profile contains the expected sample count. Verify the order and confirm **Prepare MRD**.

![Radial signal paired with indexed CSV coordinates](guide/kspace-coordinates.png)

For your own data, signal and trajectory may use different supported formats. Examples include a complex NPY with NPZ coordinates or a MAT signal with a CSV trajectory. If the axes are reversed, correct the axis assignment in the form. If units are cycles/m, convert using FOV in meters divided by matrix length on each axis, or select that unit in the UI. Radians/m also require division by 2π. A temporal frequency such as rad/s is not a spatial coordinate.

## ⑤ Reconstruct and compare the magnitude

For Cartesian data choose **Prepare profiles → Reconstruct with RSS**. For non-Cartesian data select **Reconstruct radial** or **Reconstruct spiral**, then **Confirm and reconstruct**. Wait for **RSS magnitude**. You should see the same large disk and two smaller features in all three results.

| Cartesian | Radial | Spiral out |
| --- | --- | --- |
| ![Cartesian RSS](guide/kspace-cart-rss.png) | ![Radial RSS](guide/kspace-radial-rss.png) | ![Spiral RSS](guide/kspace-spiral-rss.png) |

## ⑥ Find the output

The script writes `results/<sampling>.jld2` with the array `rss`. In the browser, enable **Julia** and **PNG** under **Save beside the input** before running. Open the folder named in the **Saved** message beside the selected signal. The numerical data are in `RSS/julia/reconstruction.jld2`, the image in `RSS/png/magnitude/slice-0001.png` and the run settings in `RSS/settings.json`. The working MRD is temporary. The three input folders remain independent.
