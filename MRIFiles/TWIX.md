# Siemens VD/VE signal readers

MRIFiles uses [MRITwixTools.jl](https://github.com/MagneticResonanceImaging/MRITwixTools.jl) by default. This revision requires Julia 1.9 or newer. Install the branch version of MRIFiles and instantiate its dependencies. No additional import or environment variable is required to activate Twix decoding.

```julia
using MRIFiles, MRIBase

src = SiemensFile("input.dat")
inspectSiemens(src)  # choose the imaging measurement for this acquisition
m = 2                # example only
x = readRawSiemens(src; measurement=m)
raw = RawAcquisitionData(src; measurement=m)  # supported Cartesian data
legacy = readRawSiemens(src; measurement=m, reader=:native)
```

Both entry points accept `reader=:twix` (default) and `reader=:native`. The native option is the previous VD/VE implementation. Neither path retries a failed read with a different reader. A profile subset is indexed in one-based acquisition order.

## Responsibility and limits

MRIFiles checks RAID and DMA boundaries, channel headers, sample counts and scan order. MRITwixTools reads complex data without reflection correction, regridding, averaging or oversampling removal. MRIFiles retains the reverse flag and normalizes Cartesian centers. Supply verified ADC coordinates in cycles per pixel for custom 2D trajectories. A Pulseq label alone does not determine them. This adapter does not enable every scanner generation supported by MRITwixTools.

The adapter uses the MRITwixTools 0.1.1 image offsets and the block decoder behind `unsorted`. This avoids materializing the full measurement just to read a subset. The block API and offset metadata are version-sensitive. Check `test/testTwix.jl` when updating the dependency. Never share raw signal or derived MRD files without authorization.

## Export a verified MRD

```julia
report = convertSiemensToMRD(src, ISMRMRDFile("new-output.mrd"); measurement=m)
@assert report.reader === :twix
```

To select the compatibility reader, pass `reader=:native` to the converter. For a supported non-Cartesian plane, supply `trajectory`, `encodedSize=(nx,ny)` and `encodedFOV=(fx,fy,fz)` in millimeters. Use a new output path. Both readers go through the same geometry, serialization and readback checks.
