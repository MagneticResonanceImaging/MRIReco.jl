# Import signals and coordinates by content

1. Open **Reconstruction**. Choose **Select file** for one acquisition or select multiple files in the same directory. Use **Select folder** to scan its immediate contents. Use the all-files filter for renamed inputs.
2. Open the numbered acquisition. A complex array can be a signal. A real array can be a trajectory, timing vector or another measurement. Check the dimensions against your acquisition.
3. For non-Cartesian sampling, use **Review source** to inspect a possible coordinate file. Alternatively, use **Select trajectory file** to browse elsewhere. For example, combine complex NPY samples with JLD2 coordinates or choose separate datasets in one NPZ.
4. Verify the array, axis order, units and sampling order before confirming. Cartesian data on a regular grid do not require a separate trajectory. See [standalone k-space](kspace.md) for the reconstruction steps.

A candidate is only a possible match. Equal dimensions do not establish a common recording, orientation or sampling order. If a folder contains unrelated acquisitions, select only the intended files. The browser shows numbered candidates with decoder labels and shapes. A label describes how to read the data and can differ from the original suffix.

## What the importer recognizes

| Content | How it is recognized |
| --- | --- |
| Siemens VD/VE | Measurement directory with bounded, non-overlapping ranges. Full inspection follows selection. |
| MRD in HDF5 | Local dataset group, XML header and acquisition dataset. The classifier does not load the signal. |
| NPY and NPZ | Numeric array headers and archive members. Complex signals and real coordinates are listed separately. |
| JLD2, generic HDF5 and HDF5-based MAT | Supported numeric datasets through the HDF5 reader, labeled `.jld2`. Arbitrary objects are unsupported. |
| Little-endian MATLAB level 5 | Supported numeric matrices, including compressed matrices. |
| Delimited tables | Signal headers include `sample,profile,channel,real,imag`. Coordinate headers include `kx,ky`. Simple tables can use commas, tabs, semicolons or spaces. Existing Siemens trajectory CSV files keep their own schema. |

Headerless C64, DF and CFL still need their suffix and layout information. A renamed file must retain its original bytes for [project replay](projects.md). Recognizing a three-axis coordinate array does not enable a new 3D reconstruction method. The current viewer and reconstruction routes keep their own dimensional limits.

## Limits and troubleshooting

The first pass reads up to 65,544 bytes per file. A selection allows up to 100 candidate files and a directory scan checks at most 4,096 entries. Numeric inspection runs in a separate Julia process and can take longer on first use. Numeric inputs are capped at 128 MiB. NPZ files must contain at most 64 uniquely named, flat NPY members with simple alphanumeric or underscore stems. Each member is limited to 128 MiB, with at most 256 MiB expanded in total and a maximum declared expansion ratio of 512 to one. NPY arrays are limited to eight million elements. Object arrays and nested archives are unsupported.

When a source is missing, check its header, dataset type and size. Export plain numeric arrays if the original contains objects. Re-select files after editing them. Never infer physical units from an extension.

## Verification

Run `julia --project=MRIRecoUI MRIRecoUI/test/input_probe.jl` from the repository root. The fixtures use synthetic measurements and temporary files. They cover renamed inputs, mixed containers, invalid archives, stale selections and browser metadata privacy. For the browser test, enable `MRIUI_WORKSPACE=1`, `MRIUI_KSPACE=1` and `MRIUI_PROBE=1` with the existing browser harness.
