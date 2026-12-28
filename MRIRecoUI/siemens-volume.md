# Reconstruct a Siemens volume

## Start with the measurement

1. Open **Reconstruction → Select file** and choose the original Siemens VD/VE RAID `.dat`. Select the imaging measurement if the file contains more than one. The reader excludes synchronization records, noise adjustments, feedback, phase corrections and reference-only profiles.
2. In **3D acquisition**, choose one group if prompted. The six numbers are slice, echo, repetition, average, phase and set, in that order. They are zero-based. Partition and segment remain inside the group. Switching groups clears previous coordinate assignments. A group of 2D slices does not establish a volume.
3. Review the channel IDs, dwell, encoded grid, field of view and measured coverage. Check the limits and evidence below. A complete Cartesian grid needs no trajectory file.
4. Choose **Reconstruct Siemens volume** and open the 3D viewer. Use the linked crosshairs to compare acquisition planes. Multiple channels produce RSS and retain individual complex channel images. CUDA is preferred when available. A failed device worker retries on CPU. The result uses the encoded grid. See [3D projects and export](volume-projects.md).

## Planar Pulseq measurements

Some Pulseq interpreters advertise a 3D container for a 2D ADC train. If the encoded partition count is one and the acquisition has no partition variation or unsupported counters, the inspector offers **2D sampling trajectory**. Supply matching XY nodes in acquisition order. The filename alone cannot establish dimensionality. A nominal trajectory can pass sample-count and dwell checks without establishing orientation, scanner delays or the correct FOV. Confirm missing geometry against the sequence before using the result.

## Partial Cartesian acquisitions

The inspector reports acquired phase lines and the percentage of retained ADC samples separately. The reader places each line using its measured readout center, phase and partition center counters, discard counts and reverse flag. It rejects repeated or out-of-range placement.

For a supported partial grid, **Fill missing samples and lines with zeros for this preview** is off initially. Check it only to request a zero-filled direct reconstruction. Zero filling can cause blur, ringing and aliasing. It does not estimate missing data or correct undersampling. The acquired signal saved in MRD remains unchanged. [Advanced 3D reconstruction](advanced-3d.md) excludes the missing samples from the iterative data fit. B0 correction remains disabled for a partial Cartesian Siemens readout. This workflow does not crop readout oversampling.

## Supply verified XYZ coordinates

A Pulseq label or a regridding flag alone cannot establish a sampling path. For a supported non-Cartesian group with multiple partitions or a 3D dimension declaration, use **Select trajectory file**. Provide a packed three-component coordinate array or indexed CSV in the exact ADC order of the selected group.

- Choose nominal, measured or explicit coordinates. The source label records your assertion. Verify units, component order, all three polarities, the matrix and the full volume FOV in millimeters.
- Numeric files use the existing NPY, NPZ, JLD2 or supported MAT reader. Select a dataset when needed. Assign the sample, profile and component axes explicitly if sizes coincide. For CSV use columns `profile,sample,kx,ky,kz` with one-based indices, samples varying fastest.
- Choose **Validate trajectory**. The [volume importer](volume-import.md) checks shape, sampling support, scale and timing. Only [3D radial](radial3d.md) and [3D spiral or cones](spiral3d.md) paths that pass their geometry checks enable reconstruction. A nominal trajectory can differ from the actual gradient response.
- For an optional Pulseq ADC check, append `.<measurement>.seq` to the full acquisition filename, for example `example.dat.2.seq`. Reinspect the measurement. The reader compares the sample count and dwell in each ADC definition against the selected group. A match does not verify block scheduling, sequence identity, calibration or gradient delays. This check never generates coordinates. Different definitions require manual review.

## Convert or replay

Saving a private MRD requires a verified resonance frequency in whole Hz if the protocol lacks one. Direct preview does not require a fabricated frequency. The converter includes only the selected profiles and reads the resulting MRD back to verify the encoded geometry, headers, complex samples and coordinates. XYZ nodes are normalized to cycles per voxel and stored in acquisition order. Ordered hardware IDs that fit the MRD channel mask are encoded in that mask. The reader preserves signal column order in all cases. Keep scanner data and reconstructed images private.

Reopen a supported MRD in the file inspector. The browser MRD reader accepts files up to 128 MiB. Larger saved MRDs require a Julia reader. Direct Cartesian preview streams from the selected local file into a worker and does not require loading MRD bytes into the browser. The MRD inspector's completeness rules still apply when reopening partial grids.

## Limits and tests

This adapter targets supported unpacked VD/VE records with consistent sample counts and receiver order. It limits group discovery to 1,024 groups. The Cartesian preview accepts up to 64 receivers and 170 million encoded grid elements including the additional RSS block. Direct XYZ input requires positive dwell, a stable pose when present, no discard or reverse flags, at most 128 MiB of signal and a passing 3D memory estimate. Mixed protocols, missing sampling evidence and unverified scanner variants require separate preparation.

Run `julia --project=MRIRecoUI MRIRecoUI/test/siemens_volume.jl` from the repository root. Synthetic fixtures cover group isolation, incomplete grids, stale files, optional sequence evidence and direct versus MRD reconstruction. For the optional Chromium tests set `MRIUI_WORKSPACE=1` and either `MRIUI_V07=1` or `MRIUI_V07_XYZ=1`, then run `node MRIRecoUI/test/browser.cjs`. No scanner data is distributed.
