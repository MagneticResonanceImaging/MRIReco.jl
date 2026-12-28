# Reconstruct one Siemens UTE acquisition

Start MRIRecoUI from its installed environment. In Julia, run `using MRIReco` followed by `s = MRIReco.ui(port=8080)`. Use the paired browser tab. Keep Julia running.

## Quick reconstruction

Choose **Select file** and open the Siemens acquisition. For one matching Pulseq ADC pair and one compatible measurement, choose **Reconstruct with defaults**. Check the scan summary and confirm that the nearby trajectory belongs to this scan with **Validate and reconstruct**. Julia checks the header, coordinates and readouts before starting direct RSS. No MRD conversion is required. Use **Advanced settings** to change the mapping or choose another method. Closing the dialog or losing control cancels the shortcut before dispatch.

The single-file shortcut requires the UTE geometry and timing described below. The matrix, extent, dwell and channel count come from inspection. Nominal XY, positive polarity, samples first and cycles per meter are preset assumptions. Field correction stays off. An inconsistent header, competing matches or unsupported geometry requires manual review.

## Manual workflow

1. Under **Reconstruction**, choose **Select file** for one acquisition or **Select folder** for a series. The picker runs on the computer hosting Julia. The browser displays technical summaries without patient filenames.
2. Check the suggested measurement and choose **Inspect measurement**. When a single Pulseq measurement matches the number of paired ADC coordinates, MRIRecoUI preselects it. You can override this choice. The first recorded readout provides a sample count hint. Full validation still checks all readouts.
3. Under **2D sampling trajectory**, review a suggested source or choose **Select trajectory file**. For a single Siemens file, Julia checks conventional neighboring files with stems `ktraj_data`, `ktraj`, `trajectory` and `nodes` and extensions NPZ, NPY, JLD2, MAT and CSV. Automatic discovery is limited to four files totaling 256 MiB, subject to individual reader limits. Use the picker for other names. Links are excluded.
4. Check geometry, source, axes, units and polarity. A matching pair of flat Pulseq ADC vectors suggests samples fastest. Only the known 1,572 × 500 UTE configuration with matching header geometry and dwell suggests the 128 × 128 nominal preset. Verify the protocol even if every box is filled. Changing settings clears confirmation. **Validate trajectory** checks the mapping and displays the sampling preview. See [trajectory conventions](trajectories.md).
5. Choose **RSS / Direct**, **CG-SENSE** or **CS-TV** when offered. Select **Reconstruct radial** and confirm. The multichannel iterative routes first reconstruct the RSS reference and then open the solver controls. Review the maps, B₀ and regularization settings before running the solver. The same controls remain available from the viewer. **Save MRD** is optional.
6. Check the device and output status. Wait for **Saved**. Look beside the source acquisition for the displayed run folder and method subfolder. Keep original acquisitions and map files unchanged for replay.

A matching count alone cannot determine units, polarity, measured delays, anatomical orientation or TE. The Cartesian route uses encoding indices when validated. A 3D non-Cartesian scan requires XYZ sampling. [Volume import](volume-import.md) describes the separate checks.

## Recovery

Reload the paired tab during a run. The server owns the job. Reconnection reads the current state without resubmitting the command. A short interruption triggers capped backoff. Use **Server → Release control** and **Take control** to switch between paired tabs. Closing the controlling tab also releases control. A comparison reopens on reload when its pin revision still matches. Unsubmitted edits can be lost. Access to reconstructed images is shared by paired tabs.

The idle grace period pauses during active reconstruction and output writing. A connection check alone does not extend it. After the server stops, reopen Julia and use a verified project to reconstruct again. Server memory and unfinished jobs do not survive process termination. Sudden power loss can leave incomplete staging directories. Treat them as private and inspect them locally before cleanup.

For a picked Siemens input, one isolated inspection process can serve repeated checks on that same selection. A new selection, cancellation, validation completion, shutdown or a two-minute idle timeout releases it. Reconstruction workers remain isolated. Cartesian volume placement uses batches of at most 256 profiles and 16 MiB of raw complex samples. The full grid, coil data and solver scratch must still fit. MRD conversion and non-Cartesian volumes can retain full profile arrays.
