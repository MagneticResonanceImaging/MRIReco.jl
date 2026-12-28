# Siemens Twix imaging with MRIReco.jl

These examples run on the local checkout with Julia 1.10 or later. They use a CPU and do not require Docker. Use research data you are allowed to process. The repository includes a synthetic test generator. Keep human acquisitions, reconstructed images and executed notebooks outside version control.

## Which reader opens the Siemens file?

**[MRITwixTools.jl](https://github.com/MagneticResonanceImaging/MRITwixTools.jl) is the default signal reader** for supported Siemens VD/VE files on this branch. Installing the checkout below brings in the dependency. The adapter was tested with version 0.1.1. No separate import is needed.

- **MRIFiles** inspects measurements, validates channel IDs and acquisition order, and builds MRIBase profiles.
- **MRITwixTools.jl** decodes the complex samples in blocks without averaging, sorting profiles by line, regridding or removing oversampling.
- **MRIReco.jl** reconstructs the image. For Pulseq UTE, provide verified ADC coordinates in acquisition order.

Use `reader=:twix` or omit the keyword. To request the previous VD/VE decoder, pass `reader=:native` to `readRawSiemens` or `RawAcquisitionData`. A failed read does not switch decoders automatically. See the [reader API and limitations](https://github.com/cenarius1985/MRIReco.jl/blob/siemens-mrd/MRIFiles/TWIX.md).

## Set up the checkout

From the repository root, create a separate Julia environment. The local MRIBase change preserves sample indices for custom trajectories. Use the bundled MRIOperators for uniform and 3D B0 maps. The registered 0.4.3 release lacks both fixes even though the checkout has the same version number.

```julia
using Pkg
Pkg.activate("siemens-env")
Pkg.develop([PackageSpec(path=p) for p in (".", "MRIBase", "MRIFiles", "MRIOperators")])
Pkg.add("NPZ")
include("MRIFiles/test/testSiemens.jl")
```

In a new process start Julia with `julia --project=siemens-env`. Use the measurement summary before choosing a one-based index. A RAID file can contain a calibration measurement before the acquisition.

```julia
using MRIFiles, MRIReco
f = SiemensFile("input.dat")
inspectSiemens(f)
sample = readRawSiemens(f; measurement=2, profiles=1:4, reader=:twix)
size(first(sample.profiles).data)   # ADC samples × channels
sample.channel_ids
```

Omit `measurement` for a single unambiguous image measurement. The index scans MDH headers and skips payloads. Selecting a range limits sample materialization. The reader skips sync, feedback, noise, phase correction and reference-only records. It expects uncompressed little-endian VD/VE scans, stable channel order, constant dimensions and ACQEND. It validates scan and channel lengths. The returned metadata is a technical subset. Reading a file does not de-identify the file itself.

## Cartesian T1 volume

```julia
include("examples/siemens/t1.jl")
acq = t1_acquisition("t1.dat"; measurement=2)
img = reconstruction(acq, Dict{Symbol,Any}(:reco => "direct"))
rss = sqrt.(sum(abs2, parent(img); dims=5))
```

The encoded grid includes readout oversampling. Missing lines remain unsampled. The adjoint uses zero filling and does not perform vendor partial Fourier recovery, gradient distortion corrections, patient orientation or image registration. Inspect the center indices, encoded FOV and channel images before cropping. Use `RawAcquisitionData(f; measurement=2, encodedSize=(nx,ny,nz), encodedFOV=(fx,fy,fz))` for a known override in millimeters.

## UTE with Pulseq ADC coordinates

```julia
include("examples/siemens/ute.jl")
acq = ute_acquisition("ute.dat", "ktraj.npz"; measurement=2,
                      grid=(128,128), fov=(140.0,140.0,10.0))
img = reconstruction(acq, Dict{Symbol,Any}(:reco => "direct"))
```

Use the matching Pulseq export. The example accepts `ktraj_adc_x` and `ktraj_adc_y` or `x` and `y` vectors in cycles/m. Each ADC readout is contiguous. Supply the acquisition's actual matrix and FOV. The example multiplies by pixel size in meters. The optional `normalization=:peak` reproduces scaling to a maximum absolute coordinate of 0.5 for comparison. It does not establish a physical scale.

The public API accepts a 2 × N real matrix in cycles/pixel in the interval [-0.5,0.5]. N must match the selected ADC count. Preserve acquisition order including repeated angles. Verify echo grouping, axis directions, polarity, timing, and sequence version independently. Equal lengths alone cannot establish a match. For custom trajectories this implementation supports one slice, contrast, repetition and average with no trimming or reversal. The two paired readouts in the local example are combined in acquisition order.

## Generating nominal radial coordinates

```julia
angles = [0.0, pi/2, pi, 3pi/2]   # replace with actual acquisition order
uniform = siemensRadialNodes(angles, collect(0:0.001:0.499))
ramped = siemensRadialNodes(angles; samples=500, dwell=1.7e-6,
    delay=0.0, ramp=0.0003, flat=0.00055, down=0.0003, rate=500.0)
```

For a VD/VE measurement with an explicit mode 2 trapezoid and a matching ADC count, use `siemensRadialNodes(f, angles; measurement=2, rate=500.0, origin=0.0)`. This reads the ramp, plateau, delay, and ADC duration from the header using the [Siemens timing convention documented in mapVBVD](https://github.com/pehses/mapVBVD/blob/main/read_twix_hdr.m). It rejects missing timing and mismatched counts. It does not infer the angular schedule. This path has synthetic test coverage only.

The numbers above are illustrative. The trapezoidal model integrates gradient area to the ADC midpoint. Supply verified per-readout angles, signed rate, initial radius, ramp and timing in seconds. Pass the result via `RawAcquisitionData(f; trajectory=ramped, encodedSize=(128,128), encodedFOV=(140,140,10))` for a matching acquisition. Automatic Cartesian conversion rejects Pulseq hints and recognized regridding modes. There is no universal inference of missing angles, delays, echo assignments or actual gradient trajectories.

## Compare RSS, SENSE and compressed sensing

Use the same interface for Cartesian 2D slices, Cartesian 3D volumes and radial UTE. Start with one of the two acquisitions above. The method uses the trajectory and sampling mask in the acquisition. All three outputs have a single coil axis.

```julia
rss = reconstruction(acq, :rss)
maps = coilMapsFromDirect(acq)
sense = reconstruction(acq, :sense; senseMaps=maps, λ=0.001, iterations=6)
cs = reconstruction(acq, :cs; senseMaps=maps, λ=0.01,
                    iterations=4, iterationsCG=3, iterationsTV=5)
```

RSS combines the magnitude of the direct per-coil images. CG-SENSE uses an L2 penalty and CS uses ADMM with total variation over the encoded dimensions. Both iterative paths preserve complex output. A Cartesian 3D acquisition uses a 3D encoding operator and 3D TV. If working with an array of independent Cartesian slices, use `AcquisitionData(kspace; enc2D=true)` to avoid encoding across slices.

The default sensitivity estimate smooths the complex coil images of the first contrast and repetition before normalizing. Use independently calibrated maps when available. Reuse the same maps across echoes if comparing phase. The iteration counts above are short examples, not convergence criteria. Compare magnitudes on a shared scale and tune the regularization for each dataset. A full 3D reconstruction with many coils can require several GiB of memory.

### Save the three reconstructions

Each command takes a private input file and writes three NPY arrays into a separate output directory. RSS is real, SENSE and CS are complex. Add a one-based measurement index as the last argument if selection is ambiguous.

```shell
julia --project=siemens-env examples/siemens/compare.jl t1 t1.dat results-t1
julia --project=siemens-env examples/siemens/compare.jl ute ute.dat results-ute ktraj.npz
```

### Optional 3D Cartesian TV refinement

Install FFTW in the example environment with `using Pkg; Pkg.add("FFTW")`. Use the T1 acquisition, sensitivities and complex CS result from the comparison above. This research example takes proximal gradient steps with the measured k-space mask and isotropic complex total variation over the three spatial axes. It streams coils to reduce peak memory. The fraction multiplies the 99.7th percentile magnitude of the initial volume and is distinct from the ADMM parameter.

```julia
include("examples/siemens/t1_tv.jl")
refined = cartesian_tv3d(acq, maps, parent(cs); fraction=0.012, iterations=3, inner=6)
```

Use only a single Cartesian 3D series with pointwise normalized maps. Compare the original and refined magnitude at the same display scale. Strong regularization can change small structures.

## One Cartesian GRE image

Run `include("examples/siemens/gre.jl")` and `image = gre_image("sample.dat")` for one fully sampled 2D plane. The reader recognizes the Siemens `flReadoutOSFactor` field and ignores unused slab partitions for 2D encoding. The example crops only the oversampled readout axis after RSS combination.

## Optional correction maps

The three presets accept `correctionMap` or its alias `cmap`. For a registered frequency map in Hz with signal convention exp(−i 2π f t), use the following example.

```julia
z = ComplexF32.(2π * im .* field_hz)
maps = coilMapsFromDirect(acq; correctionMap=z)
rss = reconstruction(acq, :rss; correctionMap=z)
sense = reconstruction(acq, :sense; senseMaps=maps, correctionMap=z)
cs = reconstruction(acq, :cs; senseMaps=maps, correctionMap=z)
```

Check map orientation, sign, encoded grid, ADC times and echo reference in seconds. The T1 example assumes one gradient-echo readout per excitation, with the echo at the encoded center. Verify those assumptions for other sequences. The radial example uses nominal sample spacing and a zero time origin at the first sample. The separate FFT-only TV refinement does not support correction maps. Small synthetic 2D and 3D cases were tested. The private study examples used no measured field map.

## Convert one measurement to ISMRMRD HDF5

Use the local checkout containing the Siemens converter and the MRIBase custom trajectory fix. Keep the destination private. The file contains reconstructable signal even though the converter excludes patient text.

```julia
using MRIFiles, MRIReco
src = SiemensFile("t1.dat")
inspectSiemens(src)
dest = ISMRMRDFile("t1.h5")
report = convertSiemensToMRD(src, dest; measurement=2, reader=:twix)
@assert report.reader == :twix
acq = AcquisitionData(dest)
rss = reconstruction(acq, :rss)
```

MRIFiles writes the ISMRMRD HDF5 file and verifies it by reading it back. Check `report.reader` to confirm the signal decoder. For a compatibility comparison, pass `reader=:native` and use a new output filename.

Select the measurement for your file. Omit the keyword when there is only one image measurement. For a single-plane Cartesian GRE the same call retains the oversampled readout. Check `report.grid` and `report.fov` before cropping. For stripped protocols supply the verified `frequency_Hz` from the matching original acquisition. Cartesian overrides take `encodedSize=(nx,ny,nz)` and `encodedFOV=(fx,fy,fz)` in mm including oversampling.

For UTE use the same normalization as `ute.jl`. This example assumes ADC vectors in cycles per metre, a 128 × 128 grid and a 140 mm in-plane FOV. Use the actual acquisition geometry and verify node order.

```julia
using NPZ
z = npzread("ute.npz")
x,y = haskey(z,"x") ? (z["x"],z["y"]) : (z["ktraj_adc_x"],z["ktraj_adc_y"])
nodes = Float32.(permutedims(hcat(vec(x),vec(y)))) .* Float32(0.140/128)
dest = ISMRMRDFile("ute.h5")
report = convertSiemensToMRD(SiemensFile("ute.dat"), dest; measurement=2,
    trajectory=nodes, encodedSize=(128,128), encodedFOV=(140,140,10))
acq = AcquisitionData(dest)
maps = coilMapsFromDirect(acq)
sense = reconstruction(acq, :sense; senseMaps=maps, iterations=6)
cs = reconstruction(acq, :cs; senseMaps=maps, iterations=4, iterationsCG=3, iterationsTV=5)
```

The MRD includes the nodes. Reopening it requires no NPZ. A nominal Pulseq trajectory cannot establish the actual gradient waveform. The converter cannot derive missing angles or a field map. Verify ADC timing and set the trajectory time vector and echo reference for Cartesian B0 correction as in `t1.jl`.

To compare direct DAT reconstruction with MRD readback, run the following in a fresh session. Both paths use MRITwixTools by default. The automated regression below also compares against the previous decoder. This example holds two acquisitions and multiple images in memory.

```julia
include("examples/siemens/mrd.jl")
compare_siemens_mrd("gre.dat", "gre-check.h5")
```

## Automated reconstruction regression

The MRIFiles jobs in **All Packages (latest)** run this test on pushes and pull requests.
It creates temporary VD/VE files for two-channel Cartesian 2D, 15-channel Cartesian 3D
and 15-channel Pulseq radial 2D with supplied ADC coordinates. These are small synthetic
fixtures. No scanner files, network datasets or GPU are needed for this test.

For each case the default MRITwixTools path writes a fresh ISMRMRD file. The test
reopens it and compares its grid, channel count, complex samples and trajectory
against the native reader. RSS, CG-SENSE and CS-TV are run on both paths with
the same calibration and random seed. Images must have the expected dimensions,
be finite and nonzero, and have relative L2 error below 1e-4. This checks round-trip
consistency. It does not establish diagnostic image quality.

To run all nine comparisons locally from the repository root, start Julia and run

```julia
using Pkg
Pkg.activate(; temp=true)
Pkg.develop([PackageSpec(path=abspath(p)) for p in ("MRIBase", "MRIOperators", "MRIFiles", ".")])
include("test/testSiemensRoundTrip.jl")
```

## Attribution

Siemens reader contribution from the **Millennium Institute for Intelligent Healthcare Engineering (iHEALTH)**, Santiago, Chile. The associated research received support from ANID through the Millennium Science Initiative Program (IC120002) and FONDECYT Regular grants 1230666, 1231268 and 1241091. Additional support came from the School of Computer Engineering, University of Valparaíso, Chile, through REXE 2552/2023. We acknowledge the Center of Interdisciplinary Biomedical and Engineering Research for Health (MEDING) and iHEALTH.
