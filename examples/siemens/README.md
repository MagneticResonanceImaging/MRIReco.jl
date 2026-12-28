# Siemens Twix imaging with MRIReco.jl

These examples run on the local checkout with Julia 1.10 or later. They use a CPU and do not require Docker. Use research data you are allowed to process. The repository includes a synthetic test generator. Keep human acquisitions, reconstructed images and executed notebooks outside version control.

## Which reader opens the Siemens file?

**[MRITwixTools.jl](https://github.com/MagneticResonanceImaging/MRITwixTools.jl) is the default signal reader** for supported Siemens VD/VE files on this branch. Installing the checkout below brings in the dependency. The adapter was tested with version 0.1.1. No separate import is needed.

- **MRIFiles** inspects measurements, validates channel IDs and acquisition order, and builds MRIBase profiles.
- **MRITwixTools.jl** decodes the complex samples in blocks without averaging, sorting profiles by line, regridding or removing oversampling.
- **MRIReco.jl** reconstructs the image. For Pulseq UTE, provide verified ADC coordinates in acquisition order.

Use `reader=:twix` or omit the keyword. To request the previous VD/VE decoder, pass `reader=:native` to `readRawSiemens` or `RawAcquisitionData`. A failed read does not switch decoders automatically. See the [reader API and limitations](https://github.com/cenarius1985/MRIReco.jl/blob/siemens-dat/MRIFiles/TWIX.md).

## Set up the checkout

From the repository root, create a separate Julia environment. The local MRIBase change preserves sample indices for custom trajectories.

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

## Attribution

Siemens reader contribution from the **Millennium Institute for Intelligent Healthcare Engineering (iHEALTH)**, Santiago, Chile. The associated research received support from ANID through the Millennium Science Initiative Program (IC120002) and FONDECYT Regular grants 1230666, 1231268 and 1241091. Additional support came from the School of Computer Engineering, University of Valparaíso, Chile, through REXE 2552/2023. We acknowledge the Center of Interdisciplinary Biomedical and Engineering Research for Health (MEDING) and iHEALTH.
