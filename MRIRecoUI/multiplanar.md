# 3D reconstruction workspace

## Explore the reference

Choose **Guided practice → 3D viewer demo** in the sidebar. If the sidebar is closed, use the menu button next to MRIRecoUI. The workspace starts with a synthetic, non-cubic Cartesian reference. No file is opened and no reconstruction job starts when you enter this example.

1. Choose **Find marker**. The bright landmark should be at voxel **32 / 29 / 44**. All three crosshairs intersect the same physical point.
2. Select **Channel 1** and **Phase**. Phase is shown in radians on a fixed scale from −π to π. Background values below the magnitude threshold are masked. Select **RSS** to return to combined magnitude.
3. Switch between the two synthetic echoes at the same location. Both use a shared magnitude scale. This is a display exercise with simulated contrast.
4. Use **Reset view** to restore the middle voxel, full magnitude window and 100% zoom. Channel and echo selections are retained. **Back to reconstruction** exits the workspace.

The reference grid is 112 × 88 × 64 with 1.5 × 1.75 × 2 mm spacing. Its defined LPS axes point left, posterior and superior. In axial view, X increases rightward and Y downward. In coronal and sagittal views, Z increases upward. The marker is at (−36, −26.25, 24) mm. The displayed image preserves the physical aspect ratio of the plane.

## Inspect a reconstructed Cartesian volume

Choose **Reconstruction → Select file**. Load a supported Cartesian MRD or prepare a Cartesian k-space volume with a partition axis. Select a group, prepare the profiles and complete the direct or RSS reconstruction. Select **Open 3D viewer** in the result. Return to the original result without running the reconstruction again.

Open any supported reconstructed volume, including Cartesian groups, [radial spokes](radial3d.md), [spirals](spiral3d.md) and [echo series](volume-echo.md). Five independent 2D practice slices do not establish volumetric encoding.

The file viewer uses **XY**, **XZ** and **YZ** in acquisition order. Coordinates in mm are offsets from the first encoded voxel computed from the encoded field of view. They are not patient coordinates. The plane labels deliberately avoid inferring anatomical orientation from dimensions. Only the reconstructed group is available. Select another group in the original workflow to change echoes. Multichannel results support RSS and individual complex channels. Single-channel results expose the original complex signal.

## Navigation

| Control | Action |
| --- | --- |
| Click or drag within an image | Move the two in-plane coordinates and update all three planes |
| Slider under a plane | Move along its perpendicular axis |
| Sidebar → Go to voxel | Enter one-based X, Y and Z indices and choose **Move crosshair** |
| Arrow keys on a focused image | Move one voxel in the visible direction |
| Page Up / Page Down | Increase or decrease the perpendicular index |
| Hold Shift with a navigation key | Move five voxels, stopping at the boundary |
| Window / Level | Change magnitude width and center as percentages of the common peak |
| Zoom | Magnify all planes around the crosshair up to 400% |

The sidebar can be collapsed without losing position. On narrow screens the planes stack vertically and the sidebar opens as a bottom drawer. Viewing controls affect only this tab. No export or acquisition settings change.

## Recover the view

On a temporary disconnect or reload, keep Julia running and use the same tab. The viewer restores the crosshair, channel, echo, mode, window, level and zoom when the active reconstruction and solver revision still match. A different run invalidates the saved view. Use **Projects** for a fresh server. See [performance and privacy checks](volume-validation.md).

## Implementation and validation

The authenticated session takes a reference to the current immutable result under the session lock. Julia then extracts three planes outside the lock. Requests reference a run ID and a per-tab sequence number. Stale runs are rejected. The browser coalesces drag events and ignores superseded frames. Preview data are limited to 512 × 512 samples per plane, encoded as unsigned 16-bit values. Large planes use nearest-neighbor sampling. The voxel readout comes from the requested location in the full-resolution source. Window and zoom redraw locally.

Run `julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/multiplanar.jl`. The tests check marker positions in each plane, anisotropic spacing, signal selection, phase, bounds and stale requests. For Chrome integration, enable `MRIUI_WORKSPACE=1` and `MRIUI_MPR=1` and run `node MRIRecoUI/test/browser.cjs` with Chrome and Playwright Core available. It exercises the reference and a synthetic two-channel 32 × 24 × 5 Cartesian MRD, including return to the original viewer.

### Local verification

All 33 viewer checks passed on Julia 1.10.14 and 1.13.5. Chrome completed the synthetic reference and multichannel MRD workflows, including keyboard motion, exact voxel entry, sidebar toggling, zoom reset, channel and phase changes, a 390-pixel viewport width check and return to the original result. No patient images were used in these tests.
