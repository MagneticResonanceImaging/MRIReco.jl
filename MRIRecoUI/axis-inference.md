# Review signal axes, channels and coordinate units

In **Reconstruction**, choose **Select file** and open a complex signal array. Choose sampling. For radial or spiral data, select the matching trajectory before resolving the axes. The **Acquisition review** panel updates when either dataset or a mapping changes.

- **Read** means the input declares the order, units or group number.
- **Derived** means only one answer survives the shape and metadata checks. The channel count comes from the channel dimension. A signal without a channel axis has one channel.
- **Provided** identifies your manual selection. **Missing** calls for acquisition information. Expand **Evidence and alternatives** for the shape and compatible orders.

For example, a signal shaped 15 × 1572 × 500 and coordinates shaped 500 × 1572 × 2 constrain the coil axis to the first dimension. Without labels, 500 and 1572 could still exchange roles. If the coordinates declare sample, profile, component, the form fills channel, profile, sample and 15 channels. It never infers physical units from maximum radius.

## Correct a mapping

Choose **Spatial dimensions**, then **Axis order** in the displayed array order. Select the appropriate coordinate layout and units. For separate arrays specify the dataset numbers in X,Y order. Verify component order, polarity and centering independently. **Swap sample and profile** changes the signal interpretation and requests a fresh coordinate layout check. **Undo mapping** restores the last mapping. **Restore automatic choices** clears mapping overrides, including polarity. Changing input invalidates confirmation. Verify the final settings before **Prepare MRD**.

The reader permutes signal axes into sample, profile, optional partition and channel order without modifying source files. Swapping axes cannot repair shuffled readouts. A mismatched group or incompatible shape blocks preparation. Select a different dataset or source. Equal group numbers do not establish a shared acquisition. For a Siemens measurement the scanner reader supplies the sample, profile and active channel counts. The external coordinate form can use that shape and declared units. MRD uses its existing acquisition counters and group selector.

## Supported metadata

- Indexed signal CSV columns define the canonical order. A partition column denotes a volume.
- HDF5 numeric datasets can carry small, fixed-length scalar string attributes `axes` and `units` (up to 128 bytes), plus an optional integer `group` from 0 to 65535. Use the axes **as displayed by the Julia reader**. Check dimension order when exporting from other libraries. Variable-length attributes are not interpreted.
- NPZ members can optionally name a signal `signal__cps.npy` or `kspace__spc.npy` and coordinates `nodes__spd__cycles_m.npy` or `trajectory__dsp__rad_pixel.npy`. Plain NPY and unnamed arrays may need manual input. These names are optional MRIRecoUI conventions.
- Axis letters are `s` sample, `p` profile, `c` channel, `z` partition and `d` coordinate component. HDF5 also accepts comma-separated full names. Supported units include `cycles/m`, `1/m`, `rad/m`, `cycles/pixel`, `rad/pixel` and centered `grid` offsets. Per-voxel labels map to per-pixel labels in the planar form. NPZ uses underscores instead of slashes.

Choose [3D explicit XYZ](volume-import.md) to normalize and review three-component packed coordinates. They do not prove volumetric coverage. Validated spherical spokes support [3D radial reconstruction](radial3d.md). Verified stacks and explicit XYZ windings support [3D spiral reconstruction](spiral3d.md). Flat coordinates need a verified fastest index. Supply missing FOV, matrix, dwell and frequency from the acquisition. Confirm sampling, signs and any manual overrides. The form does not learn defaults from previous patients.

## Verification

Run `julia --project=MRIRecoUI MRIRecoUI/test/axis_inference.jl` and `node MRIRecoUI/test/axis-inference.cjs`. For the browser harness, enable `MRIUI_WORKSPACE=1`, `MRIUI_KSPACE=1`, `MRIUI_PROBE=1` and `MRIUI_INFER=1`. It uses synthetic complex NPY and labeled HDF5 data, checks manual overrides, undo and reset, then prepares MRD and reconstructs spiral RSS.
