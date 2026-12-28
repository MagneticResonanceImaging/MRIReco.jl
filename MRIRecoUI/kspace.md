# Reconstruct standalone k-space

[Follow the six-step k-space tutorial](standalone-tutorial.md) to reconstruct Cartesian, radial and spiral arrays in Julia and in the browser. The examples generate their own inputs.

Use **Reconstruction > Select file** to open a single signal array. You can also select the signal and coordinates together or open their folder. Review [possible coordinate sources](input-probes.md) before confirming the trajectory.

## Identify the axes

Start with [Acquisition review](axis-inference.md). Attach the matching coordinates first and supply only unresolved values or corrections.

1. Choose the complex signal dataset by its displayed shape and type. Check your acquisition notes before choosing **Cartesian**, **Radial** or **Spiral out**. Signal values and array shape alone cannot establish sampling.
2. If unresolved, select **2D** or **3D** for a three-axis array. Two axes mean a single-channel plane. Four axes represent an encoded volume with channels. Separate echoes, repetitions and independent slices before importing.
3. Verify **Axis order** from left to right in the displayed shape. The reader handles NumPy C and Fortran memory order. Do not reverse a Python shape just because its memory is row-major. The form derives sample, profile and channel counts from your selection. An indexed CSV declares the axes directly.
4. Enter the physical FOV in millimeters, slice thickness for a plane or total Z FOV for a volume, dwell time in microseconds and resonance frequency in Hz. These describe the acquisition and cannot be inferred reliably from complex values. For non-Cartesian scans also enter the target X and Y matrix.
5. Verify the choices and select **Prepare MRD**. The local worker builds a temporary acquisition. For Cartesian data prepare the acquired group, then reconstruct it. For radial or spiral data review the coordinate plot and confirm reconstruction. Single-channel images use direct reconstruction and multiple channels provide RSS and coil views.

| Displayed shape | Example assignment | Meaning |
| --- | --- | --- |
| 15 x 1572 x 500 | Channel / Profile / Sample | 15 coils, 1572 readouts, 500 ADC points per readout |
| 256 x 192 x 24 | Sample / Profile / Partition | Single-channel 3D Cartesian volume |
| 256 x 192 x 24 | Sample / Profile / Channel | 2D Cartesian image with 24 coils |
| 2 x 3 x 8 x 16 | Channel / Partition / Profile / Sample | Two coils and three partitions |

## Sampling and coordinates

**Cartesian** requires a fully sampled, centered grid. The matrix follows the signal axes. No coordinate file is used. A partition axis denotes Fourier-encoded depth, not a stack of independent slices.

**Radial** requires ordered straight spokes through the origin in at least two directions. **Spiral out** supports 2D outward interleaves starting within 10 percent of their outer radius, with at least eight samples, nondecreasing radius, consistent angular progression of at least half a turn and angular increments below a quarter turn. Inward and in-out scans are unsupported in this method. See [3D sampling review](volume-import.md) for explicit XYZ and encoded stacks.

Choose **Select trajectory file** for either non-Cartesian mode. Select the same archive again if it contains both signal and coordinates. The coordinate input can use a different format from the signal. Choose units, component order and polarity. Automatic layout requires one compatible permutation. Equal dimensions can make layouts ambiguous. Choose the exact order of XY, sample and profile in that case. For flattened inputs specify which index changes fastest. Dataset numbers such as `#1` or `#1,#2` identify a packed array or separate components. Verify sample correspondence against the sequence.

The reader normalizes to XY by sample by profile in cycles per pixel using the matrix and FOV. See [coordinate formats and units](trajectories.md). Supply actual ADC positions. The application does not infer missing coordinates or trajectory delays.

## File contracts

| Format | Signal | Coordinates |
| --- | --- | --- |
| NPY / NPZ | Complex64 or complex128 numeric arrays | Float32 or Float64 packed or paired arrays |
| MAT | Little-endian level 5 single or double complex matrices, including zlib compression | Real single or double matrices |
| JLD2 / HDF5-based MAT | Plain unfiltered top-level complex datasets with paired real and imaginary fields | Plain unfiltered floating-point datasets |
| CSV | One-based indices and complex components, as below | `kx,ky` in declared flat order or `profile,sample,kx,ky` in acquisition order |

Example 2D signal CSV rows follow. Include every index exactly once. Add a one-based `partition` column for a volume. Headers determine column order.

```csv
sample,profile,channel,real,imag
1,1,1,0.015,-0.001
2,1,1,0.018,0.003
```

Signals are converted to ComplexF32. Object arrays, pickled objects, MATLAB structs and sparse arrays are unsupported. Limits include 128 MiB per file, eight million complex values, 64 channels, 65536 records and one million sample-profile pairs per partition. The existing MRD memory checks also apply. Non-Cartesian matrices must have even axes. Patient geometry requires separate evidence for [DICOM export](dicom.md).

Run `julia --project=MRIRecoUI MRIRecoUI/test/kspace.jl` and `julia --project=MRIRecoUI MRIRecoUI/test/trajectory_arrays.jl`. The optional browser test accepts `MRIUI_WORKSPACE=1` with `MRIUI_KSPACE=1` to exercise the spiral workflow from selection through RSS.
