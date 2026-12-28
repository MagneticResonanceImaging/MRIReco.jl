# Sampling lab

Choose **Guided practice → Sampling lab**. By default each experiment uses the same asymmetric, single-channel phantom, five independent 128 × 128 slices and a 200 × 200 mm in-plane field of view. The preview shows the sampling positions in k-space. The lesson choices and real-file workspace remain separate.

## First experiment

1. Choose **Set full Cartesian baseline**, then **Run experiment**. Find the small bright marker at the upper left of the middle slice. Inspect magnitude and phase.
2. Reopen **Sampling lab**, choose **1/2** and run again. Look for a shifted copy along the phase direction. Use the same slice and display settings.
3. Change to **Cartesian / random**. Try seeds 42 and 43 with zero noise. Notice how the missing lines redistribute artifacts. The central eight lines are always acquired.
4. Select **Radial spokes**, then **Spiral interleaves**. Compare each full pattern with its quarter-sampled version. Look for streaks and curved artifacts. The sampling fraction is relative to each family, so the families can have different numbers of samples.
5. Fix a pattern and seed. Compare noise settings of 0%, 5% and 20%. Windowing changes the display. It leaves the simulated samples unchanged.

**Run again** reuses the displayed parameters. To keep an experiment, use **Projects → Capture latest run → Save project**. On reopening, choose **Replay project**. The phantom needs no input files. The project records the family, reduction factor, integer noise percentage and seed in that order. Older phantom projects without options keep their fully sampled, noiseless behavior.

## Acquisition model

| Family | Full pattern per slice | Reconstruction |
| --- | --- | --- |
| Regular Cartesian | 128 lines of 128 samples, retaining every Rth line including DC | Zero-fill omitted lines, direct Cartesian reconstruction |
| Random Cartesian | 128 lines, eight central lines plus a seeded selection without replacement | Same zero-filled reconstruction |
| Radial | 192 equally spaced spokes over a half turn, 128 samples per spoke | Density-weighted adjoint NUFFT |
| Spiral | 32 equally spaced outward interleaves, three turns and 768 samples each | Density-weighted adjoint NUFFT |

R is 1, 2, 4 or 8. The radial and spiral simulations encode the phantom at the specified coordinates with MRIReco's nonuniform Fourier operator. Coordinates use cycles per pixel. The radius approaches 0.5. The reconstruction uses circular support. The nominal trajectories are educational and do not model scanner gradient limits or timing errors.

Noise is independent, zero-mean complex Gaussian noise. The requested percentage (0–50, whole numbers) sets its expected RMS relative to the acquired noiseless signal RMS over all five slices. Noise is added only to acquired samples. The Cartesian mask is shared across slices. The noise varies across slices. The seed (0–999999) controls separate mask and noise streams. With zero noise it only affects the random Cartesian subset. A new seed changes both streams when random sampling and noise are enabled.

CUDA is preferred when available for Fourier encoding and reconstruction. Coordinate generation, mask selection and noise generation run on the host. A failed GPU job is retried on CPU. The displayed stages identify the actual backend. Small numerical differences can occur across devices and library versions.

## Reproduction and checks

Download the viewer's Julia recipe to reproduce the experiment on CPU in the standalone MRIRecoUI environment with MRIReco and FFTW available. The recipe exposes `result.source`, `result.k` and `volume`. For non-Cartesian runs it also exposes `result.nodes`. Use the Projects script or notebook for device-aware replay.

Run `julia --project=MRIRecoUI MRIRecoUI/test/sampling_lab.jl` from the repository root. The tests cover input bounds, mask counts, seed repeatability, noise, reference recovery, trajectory extent, magnitude similarity, project capture and execution of the Julia recipe. For the optional Chrome test set `MRIUI_WORKSPACE=1` and `MRIUI_LAB=1` and run `node MRIRecoUI/test/browser.cjs` with Playwright Core and Chrome available.

## Worked guide — 2D spiral

Continue with the [3D spiral lab](spiral3d.md) to explore Fourier partitions and cones.

Start with **Spiral interleaves → All**, 0% noise, seed 42. Check that 32 arms leave the center of the preview. Run the experiment and keep the middle slice as a reference. Repeat at 1/4 (eight arms), then 1/4 with 5% noise. Keep the window fixed. Compare the boundaries of the lower-right disk before looking at the background. Fewer arms change spatial coverage. Noise changes the acquired complex values. Save each run separately if you want to repeat the comparison.

For your own outward spiral, return to **Reconstruction → Select file**. As an example, a complex array of shape `15 × 32 × 768` can mean 15 channels, 32 interleaves and 768 ADC samples. Confirm against the protocol, then select **Spiral out**, **2D**, and **Channel / Profile / Sample**. For nodes shaped `768 × 32 × 2`, use sample, profile, component order. Check component polarity, units, target matrix, FOV and ADC timing before preparing the MRD. Use the [standalone input guide](kspace.md) for supported formats and constraints. Never use the exercise coordinates for scanner data without independent verification. Each of the five practice slices is a 2D acquisition.

## Local validation

Julia 1.10.14 and 1.13.5 each passed 40 sampling and recipe checks. On a clean central slice, cosine similarity of reconstructed and reference magnitudes reached 0.9904 for radial and 0.9925 for spiral sampling. This metric is insensitive to global scale. Chrome completed a quarter-sampled spiral run with 5% noise and captured the project. GPU runs on a GeForce RTX 4060 completed radial, spiral and random Cartesian sampling. Replaying the random Cartesian experiment on that device gave a maximum absolute complex difference of zero. These are synthetic checks.

## Five echoes on a fixed slice

In **Guided practice → Sampling lab**, enable **Simulate five echoes of one slice**. The defaults use 10 ms spacing, T2 of 60 ms, TR of 1000 ms and T1 of 800 ms. TR must cover the final echo. The five frames share the same phantom, spatial encoding and signal scale. The viewer shows the echo index and TE in milliseconds. Try full sampling with noise off before changing the mask.

For echo number n from 1 to 5, TE = n × spacing. The synthetic multiplier is (1 − exp(−TR/T1)) × exp(−TE/T2). The recovery factor is a teaching approximation. This exercise does not fit tissue parameters. A single RMS reference sets the added noise for the stack. Save the project or export its Julia recipe to reproduce all eight settings. Older four-parameter experiments retain the five-slice model.

The optional lab_reference.jl test compares regular masks with MRISampling and ideal refocusing amplitudes with MRISimulation. It uses the two packages from this checkout in a separate test environment.
