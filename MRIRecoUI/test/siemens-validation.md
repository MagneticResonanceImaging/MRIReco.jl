# Siemens VD/VE inspection validation

## Reader boundary

The released MRIFiles 0.3.2 environment lacks the complete Siemens reader from the fork. [SiemensReader](../src/siemens_reader.jl) adapts the reader from commit `698402e6` to an open local stream. It leaves the installed MRIFiles package unchanged. Its internal `inspectSiemens` indexes measurements. The selected measurement is read with `readRawSiemens` in batches of MRIBase `RawAcquisitionData` profiles. No MRD serialization, trajectory generation or reconstruction runs in this path.

The catalog accepts up to 100 visible, regular, single-link files directly in the approved folder. The suffix check is case-insensitive. The MRD and Siemens catalogs are separate. Refresh replaces the opaque selection IDs. The server checks file identity and metadata before and after the read. Metadata checks cannot guarantee integrity against deliberate replacement. Use trusted local files only.

An isolated Julia process receives the approved path and file signature over a private pipe. It checks the open file against the signature, reads in place and returns a restricted summary. Paths, RAID identity fields, arbitrary header strings, scan identifiers and raw sample arrays are excluded from browser messages. Progress and errors use fixed English messages. A disconnected or read-only client cannot start a new inspection. Cancelling invalidates the request revision and stops the worker.

## Limits and interpretation

| Input | Accepted range |
| --- | --- |
| File | Nonempty, up to 4 GiB, unpacked Siemens VD/VE RAID on little-endian systems |
| Measurements | 1–64 nonoverlapping entries within the file |
| Header | Up to 64 MiB per measurement |
| Records | Up to 500,000 before the acquisition end marker per measurement |
| Signal | Up to 256 channels and 16 MiB per image readout |
| Batch | Up to 256 profiles and 16 MiB of complex sample payload |

The batch size bounds signal storage per batch. Indexes, counters, header parsing, the Julia runtime and temporary allocations require additional memory. The scan visits every selected image record and validates finite complex samples, length, dimensions, channel identity and order. Measurements containing no image records are excluded from selection. A packed or malformed record can invalidate the file during indexing.

For supported Cartesian data, the encoded readout width uses the base resolution multiplied by the header oversampling factor, defaulting to one when missing. An explicit 2D dimension overrides an unused partition default. If the dimension field is absent, multiple partitions are declared and only one is observed, the inspector withholds coverage. The base grid describes protocol fields. It is not a verified image geometry.

The line and partition counters are shifted by their center offsets. Retained sample counts exclude the head and tail cutoffs. Coverage requires valid placement and a single series without duplicate phase positions. The sample fraction counts retained positions per channel over the encoded grid. It is not a density compensation estimate. Pulseq hints, ramp regridding and unknown trajectories require separate verification.

## Reproduce

Install the dependencies in the [user guide](../README.md). Run from the repository root. The browser test uses Playwright Core and the local Chrome executable specified by `CHROME`.

```sh
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/runtests.jl
node MRIRecoUI/test/browser.cjs
```

To try a generated two-measurement file, run this once from Julia with the MRIRecoUI project active.

```julia
using MRIRecoUI
include("MRIRecoUI/test/siemens_fixture.jl")
folder = mktempdir()
synthetic_raid(joinpath(folder, "demo.dat"); measurements=2, planar=true)
server = serve(input_root=folder)
```

Choose **Inspect Siemens .dat**, **Inspect file**, **Measurement 2** and **Inspect measurement**. Expect two image profiles, two channels, one sync record, two auxiliary records and full Cartesian coverage. The encoded width is four samples and the base width is two. Call `close(server)` when finished.

## Evidence

[Julia tests](siemens.jl) exercise a multi-measurement GRE fixture, asymmetric partial Cartesian coverage, 15 and 21 columns, Pulseq and regridding hints, ambiguous dimensions, malformed scans and changed channel order. Session checks cover ownership, stale commands, cancellation, source changes and privacy markers. [Chromium tests](browser.cjs) exercise explicit selection, the report, a narrow viewport, error recovery and return to the MRD workflow. Automated tests use generated inputs only.

Julia 1.13.5 and 1.10.14 each passed 44 Siemens assertions and 442 regression assertions. The Siemens test set took 12.9 seconds in each run, including worker startup. Results are specific to the tested environment.
Chromium 159.0.8154.113 passed the complete browser workflow on both Julia versions.
