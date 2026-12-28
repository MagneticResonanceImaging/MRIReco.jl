# Review volumetric sampling

Start in **Reconstruction** and choose **Select file**. You can inspect an existing MRD volume or prepare a temporary MRD from a complex array and coordinates. Open **3D sampling review** in the acquisition dialog to inspect the encoded volume. XY, XZ and YZ show sampling positions in k-space. Use **Open 3D viewer** after a supported Cartesian, radial or spiral reconstruction to inspect image planes.

## Choose an input

| Acquisition | Signal in canonical order | Required coordinates |
| --- | --- | --- |
| Cartesian | Sample, profile, partition, optional channel | Centered lattice from the grid and counters |
| **3D explicit XYZ** | Sample, profile, optional channel | One XYZ triple per ADC sample |
| **Stack of stars** or **Stack of spirals** | Sample, profile, partition, optional channel | One repeated XY path for all ascending Fourier partitions |

### MRD

Open the MRD and select the acquired group by slice, contrast and repetition. The encoded Z dimension must exceed one. Independent slices are never joined to create partitions. Cartesian groups can use the existing direct and RSS paths when eligible.

For external MRD with embedded non-Cartesian coordinates, choose **Embedded units**, check **Partition encoding** and click **Validate volume**. This rereads the unchanged source and updates the reports. Check the group selector again after validation. Use explicit XYZ for three components and a verified stack for two. Existing MRD stacks can have different paths per partition. A repeated path means matching in-plane readouts across all represented partitions. It does not establish full sampling or validate the declared sequence family.

### Standalone arrays

1. Open the signal, choose sampling and attach the matching coordinate source. Use [Acquisition review](axis-inference.md) to check the displayed array order. A three-dimensional trajectory can describe a volume even when the signal has no partition axis.
2. Supply the reconstruction matrix and FOV in millimeters. For explicit XYZ enter **Matrix Z**. For a stack the signal partition dimension supplies Z. Use the total Z extent of the encoded volume.
3. Choose a packed numeric coordinate dataset in NPY, NPZ, supported HDF5/JLD2 or MAT. Use the axis layout selector to distinguish component, sample and profile. Alternatively, supply an indexed CSV with `sample,profile,kx,ky,kz` for XYZ or `sample,profile,kx,ky` for a stack. Indices start at one, samples vary fastest and rows must follow acquisition order. Flat vectors and separate component datasets are unsupported in this volume adapter.
4. Verify units, component order, polarity, dwell time and common ADC order. For example, select **ZYX** if components arrive as Z, Y, X. Polarity applies after reordering. Confirm and choose **Prepare MRD**. The temporary file contains normalized coordinates. Original inputs remain unchanged.

Example: a 15 × 1572 × 500 complex signal and a 500 × 1572 × 3 coordinate array use channel/profile/sample and sample/profile/component, respectively, if verified by acquisition records. This describes 786,000 ADC positions shared by 15 channels. Neither the target matrix nor physical units follow from those counts.

## How validation works

- The worker separates acquisition groups, filters auxiliary records and checks channel masks against signal columns. If the mask is empty, column indices are local identifiers. Trimming and reversal use the same sample indices for signal and nodes. Duplicate readout keys and incompatible group metadata block the volume.
- Voxel spacing is encoded FOV divided by encoded matrix. A consistent right-handed scanner pose provides LPS geometry. Missing orientation leaves the review in acquisition space. A stack uses the encoded partition center when present and the centered grid convention otherwise. Kz is the centered partition index divided by Z size.
- The worker converts cycles/m using voxel size in meters, divides radians by 2π and converts centered grid offsets using the corresponding matrix axis. It checks every retained coordinate for finite values and the supported half-cycle range. A covariance rank check rejects planar or effectively degenerate point sets, including tilted planes. It does not certify adequate density, radiality or spiral progression.
- The browser receives at most 768 sampled points per group and 8,192 across groups. Axis ranges reflect the full group. Neither raw complex samples nor original file paths are included in the projection report.
- An unlabeled permutation of otherwise compatible readouts cannot be discovered from shape alone. Match acquisition records before confirming. A per-sample timing vector, when present in a supported numeric container, is checked against dwell time. Use a separate file for each acquisition group if identities cannot be established.

**Current scope.** [3D radial direct and RSS reconstruction](radial3d.md) are available for validated spherical sampling. [3D spiral reconstruction](spiral3d.md) supports complete repeated spiral stacks and verified center-out volumetric windings. Other trajectories remain available for inspection. The inspection worker uses CPU and bounded memory. Existing reconstruction backend selection is unchanged. Oversized files, mismatched timing and unsupported geometry require corrected inputs.

## Tests

Run `julia --project=MRIRecoUI MRIRecoUI/test/volume_import.jl` from the repository root. Fixtures are synthetic. The tests compare Cartesian data with a centered FFT, check complex values and coordinates after a round trip through MRD, verify physical scale and partition placement, and reject inconsistent mappings and degenerate coverage. For the Chromium harness enable `MRIUI_WORKSPACE=1`, `MRIUI_KSPACE=1`, `MRIUI_PROBE=1`, `MRIUI_INFER=1` and `MRIUI_XYZ=1`. Run separately with `MRIUI_WORKSPACE=1` and `MRIUI_MPR=1` for the Cartesian viewer.
