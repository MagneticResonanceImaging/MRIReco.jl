# Adaptive Siemens conversion validation

## Reproduce the workflow

Start Julia at the repository root with `julia --project=MRIRecoUI`. Generate an unpacked VD/VE test file in a temporary directory.

```julia
using MRIRecoUI
include("MRIRecoUI/test/siemens_fixture.jl")
folder = mktempdir()
synthetic_raid(joinpath(folder, "demo.dat"); measurements=2, planar=true,
    channels=collect(0:14),
    edit_header=x -> x * "sTXSPEC.asNucleusInfo[0].lFrequency = 63860000\n")
server = serve(input_root=folder)
```

1. From **Reconstruction**, choose **Inspect Siemens .dat** and **Inspect file**. Select **Measurement 2** and **Inspect measurement**.
2. Expect two profiles, 15 channels, a 4 × 2 × 1 encoded matrix and an 80 × 20 × 10 mm field of view. The synthetic protocol supplies 63,860,000 Hz. Never transfer that example value to another acquisition.
3. Choose **Save MRD** and **Save locally**. Verify the report shows the protocol as the frequency source. **Open saved MRD** should show two profiles and 15 channels. The source remains in place.
4. To exercise the missing-frequency case, generate a second synthetic file with the same arguments except `edit_header`. Refresh the Siemens catalog. Saving requires the frequency to be entered explicitly. For this artificial fixture use the same synthetic value. Select **Cancel** at confirmation to keep inspection read-only.
5. Use `close(server)` after the exercise. Julia removes this temporary directory at exit. For research data use a persistent, access-controlled folder instead.

## What conversion verifies

The installed MRIFiles 0.3.2 release lacks the fork's converter. [SiemensReader.convertSiemensToMRD](../src/siemens_conversion.jl) adapts the Cartesian branch from commit `698402e6` to the M07 file handle and approved local worker. It uses MRIBase profiles and MRIFiles HDF5 serialization. It leaves installed packages unchanged.

The reader collects numeric evidence from assignments and parameter blocks by semantic field name. It checks conflicting values and can derive the readout factor from a centered, untrimmed readout and base resolution. A dense, zero-based axis with matching center counters can fill an absent phase or partition count. These are inferences, so compare the reported grid and physical extent with the protocol. Center counters place lines on the encoded grid. The output retains oversampling, complex signal in acquisition order, reverse flags and cutoffs. Unacquired positions stay absent. No sensitivity map, trajectory or missing sample is generated.

The Cartesian path requires a single group with consistent columns, unique positions and valid readout bounds. For explicitly sampled trajectories see [2D sampling](sampling-validation.md). M07 inspection limits still apply. Saving materializes the selected profiles and a second copy for verification. Allow several times the signal size in free memory. The conversion limit is 1 GiB of signal and 65,536 profiles. The existing viewer independently enforces 128 MiB per file and its working-memory checks.

The worker opens a new staging file, reads it back through MRIFiles and compares both grids, FOVs, frequency, receiver count, trajectory kind, profile count, serialized acquisition headers and every complex sample. The session rechecks the source stamp and command revision. A hard link publishes the complete file under a random name without replacing a destination. Use a writable local file system supporting hard links. Cancellation before publication discards the staged output. A system crash may leave private staging data in the approved folder. The output contains reconstructable signal even though arbitrary protocol text is excluded.

## Independent checks

From the repository root run the Julia suite and the optional Chromium workflow with the browser prerequisites in [Siemens inspection validation](siemens-validation.md).

```sh
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/runtests.jl
node MRIRecoUI/test/browser.cjs
```

[Conversion tests](conversion.jl) cover metadata inference, missing or conflicting values, blocked trajectories, readback, counter placement, source preservation, refusal to replace an existing file, stale requests and reopening. The browser test also checks the real-file landing page, separate local and synthetic selectors, practice layout, confirmation and MRD handoff.

The Julia suite passed 522 assertions on Julia 1.13.5 and 1.10.14, including 36 M08 assertions on each version. The conversion test set took 31.7 s and 24.9 s respectively, including worker startup. These timings describe individual local runs.

For an independent schema check use Python with h5py and lxml and a local copy of the ISMRMRD version 2 schema. Run the following in the output folder with the schema available as `ismrmrd.xsd`. Schema validation is a separate test. Runtime checks use the MRIFiles round trip.

```python
from pathlib import Path
import h5py
from lxml import etree

schema = etree.XMLSchema(etree.parse("ismrmrd.xsd"))
files = list(Path(".").glob("verified-*.mrd"))
assert files
for path in files:
    with h5py.File(path) as f:
        schema.assertValid(etree.fromstring(f["dataset/xml"][0]))
```

Chromium 159.0.8154.113 completed both workflows with Julia 1.13.5 and 1.10.14. The older HTTP stack logged idle connection timeouts during the passing run. An independent XML schema check passed for the generated Cartesian export.
