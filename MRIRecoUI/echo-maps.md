# Sensitivity maps and field correction for UTE trains

Select a folder, inspect a Siemens measurement and validate its trajectory. Follow the [echo ordering guide](echo-series.md) and confirm each position, TE and unit. Use one common gain only for related acquisitions. An independent batch does not assume a common receiver basis.

Open **Receiver maps and B₀ correction**. Select **Estimate from the signal** for automatic sensitivity estimation from the first echo, or **First echo .sens.csv** for an existing normalized map. Choose CG-SENSE or CS-TV to use receiver maps. RSS combines receivers directly. Joint CG-SENSE uses the same verified sensitivity basis for the joint and independent reference solutions.

Choose **Off** for a baseline. For field correction, choose a uniform offset, **First echo .field.csv** or **Separate .field.csv per echo**. Set the frequency unit and sign. The echo reference is a zero-based sample position inside each readout, possibly fractional. It differs from the TE in milliseconds used for ordering. The solver uses ADC timestamps when available and otherwise the validated dwell. A field value is converted to angular frequency and applied once relative to the echo reference. Use the sign matching the acquisition convention.

Confirm registration only after checking the slice, acquisition orientation, timing, receiver IDs, map grid and scale. The UI blocks these optional inputs for independent scans and simultaneous image alignment. Reconstruct an already aligned train in a common frame. Different regions require separate runs. A missing scanner pose cannot establish anatomical registration. No field estimation, relaxation fitting or automatic map warping is performed.

## CSV conventions

Append the suffix to the complete filename. For example, the two sidecars for `echo01.dat` are `echo01.dat.sens.csv` and `echo01.dat.field.csv`. Place them beside the selected acquisition. Use UTF-8 text, decimal points, zero-based coordinates, X increasing first, no missing or duplicate rows. Export in reconstruction orientation and use the recorded hardware IDs in signal column order.

A two-channel, two-by-two sensitivity example with IDs 0 and 18 follows. Each receiver contributes real and imaginary values. Across channels the sum of squared magnitudes must be within 0.002 of one, or zero outside support. A fully zero map is rejected. The size limit is 64 MiB.

```csv
2,2,X-right,Y-down,0,18
0,0,0.6,0,0.8,0
1,0,0.6,0,0.8,0
0,1,0.6,0,0.8,0
1,1,0.6,0,0.8,0
```

The field header declares grid, axes, frequency units and rate units. Each row contains x, y, offset and rate. Set the rate to zero for pure B₀. For radians per second use `rad/s` in the header and the UI. The size limit is 8 MiB.

```csv
2,2,X-right,Y-down,Hz,1/s
0,0,-12,0
1,0,-10,0
0,1,8,0
1,1,10,0
```

Run once with the field off and again with it enabled using identical reconstruction settings. Compare complex outputs or magnitude images on the same scale. A nonzero field can change phase without a visible magnitude change. A synthetic test offset does not establish accuracy for a real acquisition.

The run settings and private replay recipe store the map controls and ordered SHA-256 digests. Keep the sidecars with their acquisitions when moving a project. Replay rejects different map contents before publishing output. Grid, recorded channel order and sample timing are checked independently of the digests. Check maps again when changing echo order.
