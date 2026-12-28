# F03 · Radial and UTE reconstruction

## Local workflow

Start MRIRecoUI with `serve(input_root=folder, port=8080)`. Keep raw acquisitions and outputs in a private directory outside version control. All paired tabs share results.

1. For MRD, select **Reconstruct my MRD** and inspect an ISMRMRD HDF5 file with embedded normalized 2D coordinates. For Siemens VD/VE, select **Siemens data**, inspect the measurement and use **Check trajectory** with the [indexed companion file](sampling-validation.md). The direct path leaves the directory unchanged.
2. Verify the ADC order, direction, scale, matrix, FOV, dwell and trajectory source against the protocol. A nominal Pulseq trajectory cannot establish measured gradient timing. An incorrect but plausible trajectory can still pass geometric checks.
3. Select **Reconstruct radial** and confirm. Inspect the magnitude, then select a channel to inspect phase. RSS combines magnitudes and has no phase. For a cross-check, save a separate MRD from the same measurement and repeat with its embedded trajectory.

Only one supported planar group is reconstructed. The worker requires ordered straight spokes with distinct directions, positive sample steps and known normalization. Variable spacing is allowed. The image grid must be even, 8–1024 pixels per axis, with at least one frequency bin of radial extent. Limits are 64 channels, one million ADC points, 16,777,216 complex input samples and 16,777,216 output pixels across the channel stack including the RSS allowance. Some inspectable files exceed these limits. No missing trajectory is inferred from a sequence name. No gradient delay correction, iterative solver, multi-echo fit or 3D radial reconstruction is included.

## Device selection

The server waits for CUDA discovery before dispatch. The optional CUDA environment is loaded only in the probe and reconstruction worker. The worker disables scalar GPU indexing. Cartesian and non-Cartesian images use MRIReco encoding operators with device storage. Radial density uses a Float64 NFFT plan with kernel parameter 2, oversampling 2 and ten Pipe–Menon iterations. The worker squares the ComplexF32 square-root weights once, applies the adjoint NUFFT, masks the circular FOV and computes RSS across recorded signal columns. Cartesian practice also uses GPU forward FFTs and GPU sensitivity smoothing. Host operations include profile placement, plan construction, acquisition assembly, imported map checks and viewer packing.

A missing or disabled CUDA environment selects CPU. A failed GPU worker triggers one CPU retry with the same source checks. Check the run history for **CPU fallback**. Each run starts an isolated worker. Compilation and transfers can dominate elapsed time, especially for small inputs. GPU and CPU interpolation and floating-point reductions can differ slightly.

## Reproduce the checks

Run these commands from the repository root after installing the environments described in the [README](../README.md).

```sh
julia --project=MRIRecoUI MRIRecoUI/test/runtests.jl
julia --project=MRIRecoUI MRIRecoUI/test/cuda.jl
julia --project=MRIRecoUI MRIRecoUI/test/cuda_fallback.jl
```

The first suite disables CUDA, generates local fixtures and compares Siemens and embedded MRD outputs against MRIReco direct reconstruction. It checks channel order, RSS, masking, stale inputs and rejected geometries. The second requires working NVIDIA hardware and fails on a GPU error. It compares the full complex stack with CPU for the phantom, coil practice, Cartesian 2D/3D MRD and radial samples. The maximum absolute difference is normalized by the CPU peak. Tolerances are 2e-6 for Cartesian data, 5e-5 for coil practice and 5e-4 for radial data.

The third test hides the device from the worker after simulating a successful probe. A CUDA error in the child is expected. The test requires one CPU retry and a complete stack.

For private validation, compare unwindowed arrays before display scaling. Record relative L2 error as `norm(gpu-cpu)/norm(cpu)`. Compare native and MRD reconstructions on the same device first, then compare devices with identical inputs. Keep measurements, screenshots, filenames, logs and exported images local.

## Local validation results

The CPU suite passed 601 assertions on each of Julia 1.10.14 and 1.13.5, including 41 radial assertions. Chromium 159 passed the browser workflow on both versions. On Julia 1.13.5 with an NVIDIA GeForce RTX 4060, all 24 hardware comparisons and four CPU retry assertions passed. The hardware tests use generated data.
