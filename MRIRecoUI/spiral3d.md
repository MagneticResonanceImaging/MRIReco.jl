# 3D spiral reconstruction

## Try the guided lab

Open **Guided practice → 3D spiral lab**. Use **Try 2D spiral first** for the [planar sampling lesson](sampling-lab.md).

1. Start with **Stack of spirals**, 16 arms and one receiver. Follow the orange arm in XY and XZ. Every sample in that arm has the same kz. The 64 partitions repeat the same XY pattern on a centered Fourier lattice.
2. Choose **Reconstruct spiral phantom** and **Open 3D viewer**. Move the linked crosshairs to the small bright sphere and switch **Compare** between Reconstruction and Source. Leave window and level unchanged.
3. Repeat with four arms. Examine streaks and loss of detail at the same location. Try four receivers and compare RSS with any complex channel.
4. Choose **3D cones**. Follow the rising arm in the ADC versus kz plot. A single partition index cannot describe this readout. Add 5% noise and keep the seed fixed for repeated runs.

The reference is an asymmetric 64 × 64 × 64 object over 160 mm per axis. Each arm uses four turns and 128 ADC points at 2 µs intervals. The outer radius is 0.48 cycles per voxel in the spiral plane or cone. The stack uses 64 planes and the cones use 64 inclinations. Complex noise is scaled to each simulated channel's RMS signal before weighting. The reference is noiseless. The viewer uses a fixed magnitude range for both.

## Reconstruct a file

Open **Reconstruction → Select file** and choose an MRD (.mrd or .h5). Select one acquisition group. Check the signed axes and normalized projections. For untagged inputs, verify the coordinate units, select the partition encoding and choose **Validate volume**. Choose **Reconstruct 3D spiral** or **Reconstruct 3D spiral RSS**, then open the 3D viewer.

- **Stack of spirals** requires XY ADC coordinates, a complete set of centered Fourier partitions, and matching arms identified by readout number across partitions. Independent slices cannot substitute for partitions.
- **Explicit XYZ** requires a coordinate triple at each ADC sample. The current classifier supports center-out winding with both positive and negative kz endpoints. It distinguishes cones by proportionality between kz and XY radius. More general smooth outward spirals use the same volumetric operator.
- Inspect the acquisition protocol before confirming units, handedness and order. Array shape alone cannot establish them. Correct axes using [array review](axis-inference.md). Restore shuffled records using the acquisition IDs before loading. No automatic matching of arbitrary permutations is performed.

To create three tiny test datasets, run from the repository root

```sh
julia --project=MRIRecoUI MRIRecoUI/examples/spiral3d.jl
```

Open any generated `spiral.mrd` or select `signal.npy` and attach `coordinates.npy`. Choose **Prepare MRD** after confirming the settings below. Each case has two channels, 32 samples per arm, a 16 × 12 × 8 grid, a 160 × 120 × 80 mm FOV, 2 µs dwell and 63860000 Hz reference frequency. The expected maximum is at voxel (11, 6, 6), using one-based indices.

| Folder | Sampling | Signal order | Profiles | Coordinate order | Components |
| --- | --- | --- | ---: | --- | --- |
| stack | Stack of spirals | czps | 4 per partition | spd | xy++ |
| cones | 3D explicit XYZ | cps | 32 | spd | xyz+++ |
| spiral | 3D explicit XYZ | cps | 32 | spd | xyz+++ |

Here c means channel, z partition, p profile, s sample and d coordinate. Use cycles/pixel. The 32 × 32 axes in the explicit cases require manual confirmation.

## Method and limits

MRIRecoUI validates equal readout lengths of at least 12 samples, timing, outward XY progression, consistent winding of at least half a turn, angular increments below 90 degrees and volumetric support. Explicit arms must start at the origin and change kz by at most 0.1 cycles per voxel per sample. The stack path expands kz as (partition − floor(Nz/2))/Nz. Both paths use the full MRIReco.jl 3D NUFFT adjoint with 2× oversampling and kernel size 3. Ten iterations of sampling density compensation produce weights for the actual XYZ nodes. Full density is applied once per channel before the adjoint. The shared volume adapter retains complex channels and combines magnitude by RSS for multiple receivers.

CUDA is preferred for density, encoding and RSS. The UI reports a CPU retry if CUDA fails. The existing 1 GiB planning limit, even dimensions from 8 through 512 and up to 64 channels apply. Results are in-memory previews. For scanner inputs see [Siemens 3D grouping](siemens-volume.md). For multichannel results, open [Advanced 3D reconstruction](advanced-3d.md). See [3D projects and export](volume-projects.md).

## Verification

Run `julia --project=MRIRecoUI MRIRecoUI/test/spiral3d.jl`. Set `MRIUI_TEST_CUDA=1` for device parity with scalar indexing disabled. The tests compare forward point signals and complex adjoints with a centered direct DFT. A second stack reference uses a planar DFT and centered inverse-direction unnormalized FFT across partitions. It checks separability without relying on a shortcut in the production path.

For Chromium checks use `MRIUI_WORKSPACE=1` with either `MRIUI_G3S=1` or `MRIUI_S3_FILE=1` and run `node MRIRecoUI/test/browser.cjs`. These checks use synthetic data.
