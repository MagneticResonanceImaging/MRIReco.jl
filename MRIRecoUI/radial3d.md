# Direct 3D radial reconstruction and RSS

## Use an acquisition

1. In **Reconstruction**, select an MRD with embedded XYZ nodes or open a complex signal together with its coordinate array. For standalone files select **3D explicit XYZ**. Follow the [volume import guide](volume-import.md) to verify acquisition order, units, axis directions, matrix and total field of view.
2. Select the intended group. For MRD with unspecified units, choose the recorded units and **Explicit XYZ**, then **Validate volume**. Review the XY, XZ and YZ projections, number of spokes, samples per spoke and estimated buffers. Check the selected group after revalidation.
3. Choose **Reconstruct 3D radial** for one receiver or **Reconstruct 3D radial RSS** for multiple receivers. The worker uses CUDA when available and retries on CPU if the GPU path fails. Check the run details for the actual backend. Stop a running job with **Stop and return**.
4. Open **3D viewer** to move the shared crosshair and compare all three planes. For multiple channels, switch from RSS to a receiver for complex phase. The image is in acquisition axes. See [3D projects and export](volume-projects.md) for file-backed runs.

### Eligibility

Each retained readout must be an ordered straight line through the k-space origin with at least four samples. All spokes must have the same retained length and consistently cross the center or start there. The worker tests each point and rejects nonmonotonic progression, curved paths, inconsistent modes and directions that fail to span 3D. Full spokes can have different sampling intervals. A center-out acquisition needs measurements starting at the center. A missing center, arbitrary projections, a planar UTE scan, stacks and volumetric spirals do not qualify.

The direction check detects degeneracy. It does not guarantee uniform angular coverage or establish the physical accuracy of an unverified trajectory. Verify the source and ADC order independently. The supported grid has even dimensions from 8 to 512. The planner accepts up to 64 channels and four million retained positions subject to the earlier import limits and a 1 GiB working estimate. It includes image copies, FFT workspaces, interpolation and signal buffers. It cannot predict Julia compilation, driver allocations or all library overhead. The GPU must report sufficient free memory before the operator is built.

## Guided exercise

Open **Guided practice → 3D radial lab**. The 64³ phantom has a 160 mm cubic field of view, a small bright sphere, an asymmetric dark region and no added noise. Directions follow a deterministic spherical Fibonacci sequence with a fixed angular offset.

1. Start with **Full spoke**, 4,096 spokes and one channel. Each spoke contains 64 ADC points, with the center at sample 33. Rotate the cloud. The white dot indicates the origin and the highlighted line is one readout. The plots show a subset of samples.
2. Run the reconstruction and open **3D viewer**. Move the crosshair near the bright sphere. Use **Compare** to switch between the source and its reconstruction without moving the crosshair. The lesson uses a fixed magnitude scale in this viewer.
3. Return to practice. Choose 1,024 spokes and keep the readout mode unchanged. This retains every fourth baseline spoke. At the same window and level inspect streaks outside the object.
4. Choose **Center out** to start at the origin instead of crossing it. Try four channels. The simulated sensitivity magnitudes have unit sum of squares. Compare the individual receiver images with RSS and switch to phase on a receiver.
5. Generate an equivalent file pair from the repository root with `julia --project=MRIRecoUI MRIRecoUI/examples/radial3d.jl`. The script writes a new synthetic practice directory. Open `radial.mrd`, then separately select `signal.npy` and `coordinates.npy`. Choose channel/profile/sample for the signal and sample/profile/component for XYZ. Use full spokes, cycles/pixel, XYZ order, unchanged polarity, matrix 16 × 12 × 8, FOV 160 × 120 × 80 mm, 2 µs dwell and 63,860,000 Hz. Both reconstructions should peak at voxel (11, 6, 6) using one-based indexing. For equal unlabeled dimensions, confirm axis order from the export convention before proceeding.

## Numerical method

See [GPU execution and channel order](gpu-rss.md) for device selection, weight conventions and memory checks. The shared volume adapter receives full shell weights from the radial validator. It leaves them unchanged.

The reconstruction uses the adjoint of the MRIReco 3D NUFFT with oversampling factor 2, kernel size 3 and ComplexF32 data. There is no circular shutter. For a spoke with signed radial coordinates in cycles per voxel, each sample represents a shell between adjacent midpoints, clipped at the first and last ADC positions. Its weight is `(upper³ − lower³) / 3` times solid angle per spoke, using `2π / spokes` for full lines and `4π / spokes` for half lines. This accounts for variable radial spacing under an equal-angle-area assumption. Signal amplitude is not calibrated for quantitative analysis. Channels share one encoding operator. The worker computes RSS as the square root of the sum of squared magnitudes. It retains each complex channel for inspection.

## Validation

Run `julia --project=MRIRecoUI MRIRecoUI/test/radial3d.jl`. Set `MRIUI_TEST_CUDA=1` to require the CUDA comparison. The synthetic tests verify analytic shell mass, an independent complex DFT adjoint, peak orientation, RSS, rejection of invalid spokes and MRD equivalence after array permutation. Browser harness options are `MRIUI_WORKSPACE=1` and `MRIUI_G3R=1` for practice. For the file path enable the [volume import](volume-import.md) harness and add `MRIUI_R3=1`.

### Repeated exercise and measured accuracy

Run `julia --project=MRIRecoUI MRIRecoUI/test/radial3d_benchmark.jl` on a CUDA-enabled installation to compare the noise-free source with the GPU magnitude. The first center-out multichannel run includes compilation. Each subsequent full-spoke run builds an operator, simulates measurements, applies the adjoint and copies the result to host memory.

| Full spokes, 64³, one channel | CPU seconds | RTX 4060 seconds | GPU magnitude RMSE | Relative CPU/GPU difference |
| --- | ---: | ---: | ---: | ---: |
| 1,024 | 0.085 | 0.392 | 0.1262 | 5.30e-6 |
| 4,096 | 0.204 | 1.003 | 0.1025 | 1.90e-5 |

These are individual local Julia 1.13.5 measurements. Small jobs can take longer on GPU. Timings exclude browser transport. The 16 × 12 × 8 point-source test produced relative complex errors of 7.64e-6 for full spokes and 5.86e-6 for center-out sampling against the explicit DFT. All validation inputs were synthetic. A verified scanner acquisition with 3D radial ADC coordinates remains necessary for scanner validation.
