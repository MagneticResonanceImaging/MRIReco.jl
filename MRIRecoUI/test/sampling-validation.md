# Inspecting 2D non-Cartesian sampling

M09 checks sampling geometry and provides a verified route to MRD. [F03](radial-validation.md) adds a separate radial reconstruction action. Neither stage corrects gradient delays. Do not send these readouts to the Cartesian FFT.

## Start with the file you have

- **MRD with embedded coordinates** — use **Reconstruct my MRD → Load and inspect**. The report shows the number of ADC points, readout dwell, a k-space preview and the range of Δk. Coordinates with the `MRIBase.custom.2d` marker use cycles per pixel. Other files retain their native units, marked unverified. A missing trajectory cannot be recovered from the MRD trajectory name alone.
- **Siemens VD/VE with explicit ADC coordinates** — select **Siemens data → Inspect file**. Choose the measurement and place the CSV in the same approved folder. Append the one-based measurement number and `.trajectory.csv` to the entire filename. For example, measurement 2 of `scan.dat` reads `scan.dat.2.trajectory.csv`. Click **Check trajectory**. No MRD is written at this stage.
- **Siemens with verified mode 2 trapezoid timing** — supply the angles and physical scale described below. The software will not assume uniform spacing or invent angles.

Check the acquisition order, physical FOV, matrix, dwell and source before choosing **Save MRD**. Supply a verified proton frequency only if absent. **Open saved MRD** rechecks embedded coordinates within the existing MRD viewer limits. If a source or CSV changes, inspect again. An invalid CSV can require reselecting the file. The worker accepts regular single-link files in the approved folder. It checks file stamps on binding and again at save time. Use trusted files only.

### Pulseq nominal UTE

If you already have an indexed CSV, no additional tool is needed. For a trusted Pulseq NPZ with `ktraj_adc_x`, `ktraj_adc_y` and `t_adc` or `x`, `y` and `t`, the optional helper uses Python 3 and NumPy. Coordinates must be in cycles/m and time in seconds. Use acquisition-order vectors or arrays shaped `(profiles, samples)`. Time must increase strictly, with the stated dwell within every profile. The helper refuses to overwrite a CSV.

```sh
python MRIRecoUI/bin/ute_sidecar.py scan.dat nominal.npz --measurement 2 --profiles 1572 --samples 500 --grid 128 128 --fov 140 140 10 --dwell 1.7
```

Replace every example parameter with the verified values for the selected acquisition. The helper only prepares a companion file. Julia checks the measurement when you click **Check trajectory**. A nominal trajectory represents the intended Pulseq waveform. It does not establish the actual gradient response.

### Indexed coordinate CSV

Use plain comma-separated values, decimal points and the exact headers below. This example has two spokes with four ADC samples each.

```csv
source,units,nx,ny,fx_mm,fy_mm,fz_mm,dwell_us,rate,origin
nominal,cycles/m,4,4,40,40,5,2,0,0
profile,sample,kx,ky
1,1,0,0
1,2,2,0
1,3,5,0
1,4,9,0
2,1,0,0
2,2,0,2
2,3,0,5
2,4,0,9
```

Profiles and samples are one-based, with sample varying fastest. Include every image readout in original ADC order, excluding auxiliary records. Do not sort by angle or Siemens line counter. The supplied grid and FOV define the 2D geometry. They can replace conflicting Cartesian width and oversampling hints. Frequency and timing conflicts remain blocking.

Use `nominal` for outward UTE spokes, `measured` for supplied measured coordinates or `explicit` for general 2D paths. The latter two permit curved paths. Set rate and origin to zero for explicit pairs. Supported units are `cycles/pixel` and `cycles/m`. The latter are multiplied by `fx_mm / (1000 * nx)` and `fy_mm / (1000 * ny)` respectively. Both normalized axes must lie in [−0.5, 0.5]. Values are stored as Float32. No automatic rescaling to the largest observed radius occurs.

### Calibrated trapezoids

```csv
source,units,nx,ny,fx_mm,fy_mm,fz_mm,dwell_us,rate,origin
trapezoid,cycles/m,4,4,40,40,5,2,1000000,0
profile,angle_rad
1,0
2,1.5707963267948966
```

Supply peak k-space rate in cycles/m/s, initial radius in cycles/m and one angle per profile in radians within ±2π. The Siemens mode 2 header must specify destination sample count, ADC duration, delay from ramp start, ramp-up, flat-top and ramp-down times. Times are in microseconds. Duration must match sample count times dwell and the ADC window must fit the gradient.

The implementation integrates the piecewise linear waveform at `delay + (i − 0.5) × dwell`. For 2/4/2 µs ramp/flat/ramp, no delay, 2 µs dwell and the example scale, the independently calculated radii are 0.25, 2, 4 and 5.75 cycles/m. A ramp flag by itself is insufficient. Use externally verified coordinates when this model does not apply.

## Interpretation and limits

- The preview shows at most 64 profiles and 24 sample positions per profile. The server computes Euclidean step lengths from **all** adjacent samples within each profile. It excludes jumps between spokes. A range wider than the greater of 1e-7 and 0.1% of the maximum step is labeled variable.
- A radial label indicates collinearity with the origin. It cannot verify an angle permutation with relabeled indices, orientation, physical calibration, completeness or whether an unrelated acquisition has the same dimensions. Confirm these independently.
- The Siemens path supports one 2D group with zero group counters, no reversals or discarded edges, at least two samples per readout, at most 65,536 profiles, four million coordinate pairs, 128 MiB per CSV and 1 GiB of signal. The dwell must match the scanner header. Embedded inspection requires a single consistent 2D series with positive dwell and two coordinates per sample.
- The MRD stores `other` with the `MRIBase.custom.2d` identifier. Each profile contains a 2 × samples trajectory paired with its original signal columns. The first encoding counter becomes the zero-based acquisition ordinal. The reader compares every serialized header, coordinate and complex sample on readback. Keep the original companion for provenance. Only the normalized coordinates and identifier accompany the MRD.
- Paired browsers receive aggregate evidence and a bounded coordinate preview. Keep the source, trajectory and output private.

## Reproduce the tests

Run from the repository root with the [browser prerequisites](siemens-validation.md).

```sh
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/runtests.jl
node MRIRecoUI/test/browser.cjs
```

For a synthetic example start Julia with `--project=MRIRecoUI` and run the following.

```julia
using MRIRecoUI
include("MRIRecoUI/test/siemens_fixture.jl")
include("MRIRecoUI/test/trajectory_fixture.jl")
folder = mktempdir()
path = joinpath(folder,"radial.dat")
synthetic_raid(path; planar=true, pulseq=true,
    edit_header=x -> x * "sTXSPEC.asNucleusInfo[0].lFrequency = 63860000\n")
trajectory_fixture(path)
server = serve(input_root=folder)
```

Inspect the file, check the trajectory, save and reopen. Expect eight ADC points with steps from 0.02 to 0.04 cycles/pixel. Use `close(server)` to finish. The [Julia tests](sampling.jl) compare every generated coordinate and check invalid units, counts, order, timing, angles, grouping and changed sources.

## Test record

Julia 1.13.5 and 1.10.14 each passed 560 assertions, including 38 sampling assertions. The M09 tests took 19.0 s and 16.5 s respectively in these local runs. Chromium 159.0.8154.113 passed on both versions, including the narrow trajectory preview. The older HTTP stack logged idle connection timeouts during its passing run.
