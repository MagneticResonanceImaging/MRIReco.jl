# Export reconstructed magnitude as DICOM

This optional research export applies to local reconstructions and ordered UTE batches. It produces magnitude images only. Keep JLD2 enabled for floating-point values, complex images when available and reconstruction settings.

## Before reconstructing

1. Select a file or folder. Verify the acquisition, reconstruction matrix and trajectory. For a batch, confirm the position and TE of each echo and use one common plane. Only enable alignment for matching anatomy.
2. Choose **Review DICOM geometry** in the inspector, or expand **DICOM magnitude (.dcm)** under **Save beside the input**. Validate the trajectory first for a radial Siemens scan. Prepare the desired Cartesian group for a multi-group MRD.
3. Review the populated fields and supply only missing information. Select the scanning sequence if it was unavailable. X spacing times the number of columns and Y spacing times the number of rows must agree with the available field of view to relative tolerance 0.0001.
4. Verify the center of the first pixel in patient coordinates in mm. L, P and S increase toward the patient's left, posterior and superior directions. Check two perpendicular unit vectors in that basis, first along increasing column index (array X), then along increasing row index (array Y). For a volume, enter the signed center-to-center slice step along the cross product of these vectors. Leave the step blank for one plane.
5. Confirm the geometry and select **Enable next DICOM export**. Run the reconstruction. Approval is consumed once. A new input selection clears approval. Use **Disable DICOM** to cancel a pending export.

The application can check numerical consistency. It cannot establish anatomical orientation from spacing or confirm that the entered values belong to the selected subject. Invalid geometry can prevent publication of the entire output folder. Correct the settings and repeat the reconstruction.

## Where the suggestions come from

* For VD/VE Siemens files the reader uses the acquisition position and WXYZ quaternion from each imaging scan. It follows the [Siemens converter convention](https://github.com/ismrmrd/siemens_to_ismrmrd/blob/master/main.cpp) with phase, read and slice columns. New MRD conversions retain those fields. Unique protocol FOV and extent values also prefill the trajectory form. Pulseq matrix size and actual sampling still require independent verification.
* For [MRD acquisition headers](https://ismrmrd.readthedocs.io/en/latest/mrd_raw_data.html), each image group supplies its own center, read, phase and slice directions. Reference and noise profiles do not define image geometry. Only explicit supported scanning sequence codes are accepted. Generic arrays have no assumed patient axes.
* Pixel size follows the final reconstruction FOV divided by its matrix size. The suggested thickness is the encoded Z extent divided by depth. Check it against acquisition thickness for interpolated or oversampled volumes. The first voxel center is the acquisition center minus half the span between outer voxel centers along each axis. Slice step sign follows the slice direction relative to X cross Y. Verify that normalized coordinates actually follow the scanner axes, especially for external trajectories.
* A missing or inconsistent pose leaves fields for manual entry. A batch requires the reviewed acquisition to be included and checks the poses of its echoes. A blank field means the value needs independent evidence. All suggestions remain editable.

Run `julia --project=MRIRecoUI MRIRecoUI/test/spatial.jl` for synthetic Siemens to MRD round trips, missing geometry, distinct slices and volume direction tests.

## Files and verification

Each method writes `dicom/image-0001.dcm` and subsequent numbered instances inside its new output folder. Multiple instances also produce `dicom.zip`. The paired browser offers downloads for the three most recent DICOM exports in this session. A changed or missing file requires checking the local output folder.

Each file is a derived MR image in Explicit VR Little Endian with unsigned 16-bit MONOCHROME2 pixels. The first Julia dimension becomes DICOM columns. Pixel Spacing stores Y then X. Volumes advance the position of each slice. Echo batches keep position constant and record confirmed TE in milliseconds and one-based echo numbers. Unknown single-image TE remains empty.

One peak per reconstruction method covers the entire batch or volume. Recover magnitude as `stored_pixel * RescaleSlope + RescaleIntercept` with slope equal to peak divided by 65535 and intercept zero. Truncation costs up to one quantization step. Viewer windowing and PNG contrast do not determine the stored values. The writer reopens each staged instance and compares tags and pixel data before publication.

The writer generates new UIDs, leaves patient fields blank and omits scanner headers, source paths and private tags. Anatomy may still identify a person. Keep files private. This feature has no clinical or PACS certification.

## Testing

Run `julia --project=MRIRecoUI MRIRecoUI/test/dicom.jl` from the repository root. The browser workspace test supports `MRIUI_WORKSPACE=1`, `MRIUI_ECHO=1` and `MRIUI_DICOM=1` together for a synthetic download check.

See the DICOM standard for [image geometry](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.7.6.2.html), [MR images](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.3.html) and [rescaling](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.11.html).
