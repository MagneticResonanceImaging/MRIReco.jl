# M12 · ESPIRiT calibration and channel transforms

## First run

1. Select **Reconstruct my MRD** and load a fully sampled multichannel Cartesian 2D group. Prepare the profiles and choose **Reconstruct with RSS**. For a file-free rehearsal use **Guided practice**, **Explore coils** and **Start coil practice**.
2. Open **Calibrate coils** below the receiver controls. Start with all channels and leave whitening off. Choose **Estimate maps**. The first run includes compilation. The original reconstruction remains available while the calibration worker runs.
3. Inspect **ESPIRiT map** and **Coil signal** for each output channel. Both support magnitude and phase. The maps use a unit magnitude scale. Signal magnitudes share the largest output-channel magnitude. Phase uses radians from −π to π and masks weak signal. Eigenvectors have arbitrary common phase. The first output channel is the phase reference, which can be unstable where that channel is weak.
4. Inspect **Leading eigenvalue** and the support count. Values above 0.95 are retained. The eigenvalue preview is clipped to [0,1]. Black pixels outside the mask indicate that the map was excluded there. Check whether the support covers the object. A high support count alone does not establish calibration quality.
5. Expand **Calibration spectrum**. The curve shows singular values relative to the largest on a logarithmic scale. The line marks the 2% cutoff. The kernel count is the number retained out of all singular values.
6. To try compression, select fewer **Output channels**, run the estimate again and review retained energy. A virtual channel is a linear combination of original channels. Output indices no longer identify physical receivers. Retained energy measures the fraction of squared signal norm preserved in the input basis used for compression. It is not an image quality score.
7. **Close calibration** keeps the current result in the session. **Clear calibration** releases it. **Cancel calibration** stops an active estimate. Returning from the reconstruction or stopping the server clears calibration. Existing RSS results and comparison pins are unchanged.

## Accepted data

The inspector accepts full Cartesian planes with 2–24 acquired columns and even dimensions of at least 24 pixels per axis. The product of pixel count and squared input channel count must be at most 8,388,608 to bound projector memory. Three-dimensional volumes, radial data and UTE trajectories are excluded. The tool does not infer a Cartesian calibration grid from a non-Cartesian acquisition. It estimates a single map set per run. No iterative solver or file export is triggered.

The worker consumes the full complex channel planes from direct reconstruction before display scaling or cropping. It recovers Cartesian k-space by centered forward FFT and selects the central 24 × 24 region. This is valid for the fully sampled direct path. It does not use RSS, rendered pixels or zero-filled profiles as calibration data.

## Optional noise decorrelation

**Whiten before compression** is available only if the selected MRD includes noise records. The worker rechecks the file revision and requires the same measurement, nonempty channel mask, channel count and positive sample dwell. Noise profiles must provide at least the larger of 64 and four times the channel count in valid observations after discards. Misaligned profiles, nonfinite values, nonpositive covariance eigenvalues and eigenvalue ratios at or below 1e-6 are rejected. Check the source or explicitly turn off whitening. No image region is silently treated as noise.

With samples in rows, the worker subtracts the noise mean, computes the sample covariance and forms its Hermitian inverse square root W. For compression it uses the leading right singular vectors V of the whitened signal Gram matrix. The signal uses the combined right transform W V, with identities for disabled steps. ESPIRiT is estimated directly in that transformed basis. The output signal, maps and basis matrix remain together in Julia. The browser receives summary values and one requested display tile at a time. Paired tabs share calibration results. Only the controlling tab can start or clear a run.

## R04 shared coil basis

Both this panel and [advanced 3D reconstruction](../advanced-3d.md) call the same noise adapter. It uses `MRIReco.covariance` on each centered profile with at least two valid samples. It pools the scatter matrices with a correction for differences between profile means, then divides by the total sample count minus one. A single valid row contributes to the pooled mean and between-profile scatter. This avoids concatenating the noise scan. The small covariance and its factorization use CPU Float64 precision. The worker checks the final ComplexF32 transform against identity covariance with a relative tolerance of 0.0002.

For a covariance C = L L*, the native MRIReco Cholesky transform acts on the right as B = (L inverse)*. The UI retains its symmetric W = C^(-1/2) to preserve the channel convention of saved projects. Both produce unit noise covariance. The matrix Q solving W Q = B is unitary. Compare complex coil predictions after this rotation, since a channel number in one basis can mean a different combination in the other. The parity test calls `MRIReco.decorrelateSenseMaps` on known sensitivities, applies the same basis to synthetic measurements and removes the map normalization gain before checking the recovered phase.

In production the worker estimates maps from the transformed coil images. The solver receives those maps and matching measurements without a second noise input. Compression stays optional and follows whitening. Changing compression can change the reconstructed image. Phase comparisons require a consistent map reference. This check does not establish equivalence of independently estimated eigenvector phases.

## Numerical paths and tests

The CPU path uses MRICoilSensitivities.jl for the calibration matrix and kernel eigendecomposition with power iteration disabled. The CUDA path uses device SVD, FFTs, image-domain kernel projectors and batched Hermitian eigendecomposition. Both use a 4 × 4 kernel and identical thresholds. Source checks, optional noise covariance preparation, orchestration and display encoding run on the host. CUDA execution errors trigger one CPU retry. An invalid acquisition is rejected. The completed panel reports the device used.

Run from the repository root after installing the [UI and optional CUDA environments](../README.md).

```sh
julia --project=MRIRecoUI MRIRecoUI/test/calibration.jl
julia --project=MRIRecoUI MRIRecoUI/test/coil_parity.jl
MRIRECOUI_INTEGRATED=1 julia --project=. MRIRecoUI/test/coil_parity.jl
MRIUI_TEST_CUDA=1 julia --project=MRIRecoUI MRIRecoUI/test/coil_parity.jl
julia --project=MRIRecoUI MRIRecoUI/test/cuda_calibration.jl
julia --project=MRIRecoUI MRIRecoUI/test/runtests.jl
```

The standalone CPU tests check repeatability, agreement with native ESPIRiT, supported pixels, complex signal projection, transform consistency, energy, matched and mismatched MRD noise profiles, invalid covariance, geometry gates, access control and cleanup. The hardware test disables scalar GPU indexing and requires CUDA. It compares magnitude, eigenvalues, support, rank, energy and transformed signal with the CPU path. The browser test exercises compression, phase, leading eigenvalues, narrow-screen layout, radial refusal and restoration of the original RSS image.

## Original M12 validation record

The full suite passed 677 assertions on Julia 1.10.14 and 677 on Julia 1.13.5, including 39 calibration assertions per runtime. Chromium 159 completed both workflows. The standalone NVIDIA GeForce RTX 4060 run passed all eight CUDA checks. The four-channel synthetic test had a maximum CPU versus GPU magnitude difference of 2.72e-5. Both paths retained 32 kernels and selected 811 pixels.
