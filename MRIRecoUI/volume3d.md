# Volumetric acquisition contracts

`MRIRecoUI.Volume3D` is an internal Julia module for normalized input. Contract version 1 describes one group of Fourier-encoded volumetric data per block. The [volume importer](volume-import.md) uses this contract for MRD and array review. Existing 2D practice slices and real-file paths keep their original behavior.

## Boundaries

1. A source adapter owns file access, private identifiers, archive limits and decoding. It resolves memory layout before interpreting axes.
2. An acquisition mapper resolves sample order, physical axes, polarity, units and measurement grouping. It must match signal, coordinates and times before constructing a block. Keep the original transform parameters in the private source record. The block stores transform categories and a reversible row permutation.
3. `Volume3D.Block` validates the normalized geometry, counters, samples, channel IDs and sampling representation. It neither reads files nor starts a solver. Missing evidence belongs in the review step. Never substitute a default geometry to satisfy validation.
4. A numerical worker may consume a validated block. Keep large arrays in the worker and send bounded previews to the browser. A block is an in-memory structure, not a JSON project or a browser payload.

## Data model

| Field | Meaning |
| --- | --- |
| `Group` | Local numeric acquisition ID, encoding, measurement, echo, repetition and frame. All counters are nonnegative. Create separate blocks for different groups. |
| `Geometry` | Encoded matrix (X,Y,Z) with three dimensions greater than one and positive total FOV in mm. `spacing` returns FOV divided by matrix. |
| `Pose` | Optional orthonormal right-handed direction columns and the LPS location of the first voxel in mm. Absence permits acquisition-space inspection only. A valid matrix alone does not establish patient registration. |
| `channels` | Unique hardware IDs in signal column order. The matrix determines the active channel count. IDs need not be contiguous or sorted. |
| `Readout` | Original ordinal, readout ID, shot, partition, packed offset, retained count, optional original ADC center, pre/post discards, reversal and optional timestamp in µs. Use a zero-based phase index as the Cartesian readout ID. |
| `signal` | ComplexF32 or ComplexF64. Regular input is [sample, readout, channel]. Packed storage is [retained ADC point, channel] in Julia column-major order. |
| `adc_us` | Optional vector of RF-relative times in packed order. Times may be negative. They increase within each forward row and decrease within a reversed row. Dwell in µs and TE in ms are distinct optional fields. |
| `Provenance` | Coordinate source, raw units, ordered transform categories and canonical-to-source row mapping. An empty permutation means identity. `canonical_rows` is its inverse. |

All array offsets are **one-based**. Raw ADC indices, grid counters and source ordinals are **zero-based**. `adc_indices` recovers the original ADC positions for each retained readout. A reversed row already has its signal, times and nodes in canonical order. Do not reverse them a second time. Use contiguous offsets and differing counts for ragged profiles. Gaps, overlaps, trailing samples, repeated keys and invented padding are invalid.

## Sampling representations

- `Cartesian()` stores grid locations implicitly. The zero-frequency index along an axis of length N is `N ÷ 2` in zero-based coordinates. Each retained row must include its declared center. Missing lines remain false in `acquired_mask`. Its default budget is 64 MiB. Check completeness separately before choosing a fully sampled FFT.
- `Stack(:stars, xy)` and `Stack(:spirals, xy)` hold two planar components per point. The partition counter supplies centered kz. Only use this representation for verified Fourier-encoded partitions. Mapping to a stack does not prove separability.
- `Explicit(family, xyz)` requires three components per point and varying kz. Families are `:radial`, `:spiral`, `:cones` and `:other`. These are input declarations. Physical trajectory classification, angular coverage, orientation and scanner timing need separate evidence.

Coordinates use cycles per voxel in reconstruction axes. `coordinates(block, i)` materializes only a single readout for Cartesian and stack sampling and returns a view for explicit nodes. `signalview` selects the corresponding signal rows. The contract accepts `:embedded`, `:measured`, `:nominal`, `:generated` or `:grid` provenance. Raw unit tags are `:cycles_per_voxel`, `:cycles_per_m`, `:rad_per_m`, `:rad_per_voxel` and `:grid`. A unit tag never causes automatic conversion.

## Minimal Cartesian example

```julia
using MRIRecoUI
V = MRIRecoUI.Volume3D
g = V.Geometry((4, 3, 2), (40., 60., 10.))
rows = [V.Readout(ordinal=i, readout=i%3, partition=i÷3,
                  offset=4i+1, count=4, center=2) for i in 0:5]
signal = ones(ComplexF32, 4, 6, 2)
block = V.Block(V.Group(acquisition=1), g, [20, 3], rows, signal,
                V.Cartesian(), V.Provenance(source=:grid, raw_units=:grid))
@assert all(V.acquired_mask(block))
@assert V.spacing(g) == (10., 20., 5.)
@assert size(V.signalview(block, 2)) == (4, 2)
```

For regular non-Cartesian arrays use `V.dense_block(group, geometry, ids, rows, signal, family, nodes, provenance)`. Supply nodes as [component, sample, readout]. Mismatched axes are rejected before flattening. A square shape cannot prove correct axis order. For ragged inputs pass packed matrices to `V.Block` and `V.Stack` or `V.Explicit` directly. Validation scans payloads for nonfinite values. Dense arrays share backing storage. Treat all inputs as read-only after construction and call `V.validate(block)` before reuse across a mutable boundary.

## Operator inventory and resource baseline

| Existing code | Verified scope |
| --- | --- |
| `MRIBase/src/Trajectories/3D/Cartesian3D.jl` | CartesianTrajectory3D uses profile count, samples per profile and partition count. The CPU test checks the generated nodes against the contract on a non-cubic grid. |
| `Kooshball.jl`, `RandomKooshball.jl`, `StackofStars.jl` in the same directory | Candidate simulation generators. Their presence alone does not establish a scanner trajectory. |
| `MRIReco.Trajectory` and `MRIReco.encodingOps_simple` | Explicit three-component nodes, forward NUFFT and its adjoint verified against a small independent reference. This check does not validate an inverse or density compensation. |
| `MRIReco.reconstruction` and `src/file_plane.jl` | Direct Cartesian reconstruction and existing multichannel volume packing. The block is upstream of display packing. |
| `cuda/direct.jl` and `src/radial_plane.jl` | Existing accelerator and planar worker. Review dimension-dependent shutter, density and output reshaping before using these paths for general volumes. |

`V.memory(grid, channels)` uses checked integer arithmetic. The table assumes one complex input grid and one complex output grid per channel plus one real RSS volume in Float32. These are payload sizes, not peak RAM or GPU capacity requirements. Non-Cartesian point counts, masks, maps, FFT plans, oversampling, temporary buffers and iterative workspaces require separate accounting.

| Matrix | Channels | One complex channel stack (MiB) | Two stacks plus RSS (MiB) |
| --- | ---: | ---: | ---: |
| 64³ | 15 | 30 | 61 |
| 128³ | 15 | 240 | 488 |
| 256³ | 15 | 1920 | 3904 |
| 256³ | 21 | 2688 | 5440 |

## Reproduce the checks

From the repository root, run these commands in an instantiated standalone UI environment.

```sh
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/volume3d.jl
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/volume_cpu.jl
```

The synthetic CPU test places three asymmetric complex points in a 16 × 12 × 8 volume. A centered Float64 DFT generates Cartesian data and 128 off-grid reference samples. The tests require relative Cartesian L2 error below 2e-5, NUFFT error below 1e-3 and normalized adjoint error below 1e-4. The Cartesian benchmark reports median elapsed time and allocated bytes across five warm runs. It excludes compilation, decoding, GPU execution and display. These small tests provide a regression baseline only.

### Local synthetic baseline

| Julia | Checks passed | Cartesian error | NUFFT error | Adjoint error | Median warm Cartesian time | Median allocated bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.10.14 | 63/63 | 1.80e-7 | 1.49e-4 | 4.46e-7 | 0.1393 ms | 187680 |
| 1.13.5 | 63/63 | 1.80e-7 | 1.49e-4 | 8.37e-7 | 0.1502 ms | 185618 |

The checks comprise 57 contract checks and six CPU reference checks per environment. Timings are observations from one local run, not acceptance thresholds.
