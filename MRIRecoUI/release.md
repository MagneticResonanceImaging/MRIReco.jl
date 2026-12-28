# MRIRecoUI 0.1.0 · local candidate

This checkout is for research reconstruction on the local computer. No patient data, compiled packages or model weights are distributed with this interface. The workstation owner is responsible for controlling access to the source directory and results. Keep raw data, derived images, field maps, project files, clipboard contents and pairing links private. Review exports before sharing.

## Installation and upgrade

1. Save the current project JSON, original inputs, sidecars and environment versions before changing the checkout. Finish active writes. Choose **Server → Stop server → End session**.
2. Update the checkout in a separate working copy. Keep the previous environment for reproducing older results. In the integrated fork, start Julia with `julia --project=.`, run `using Pkg`, then `Pkg.instantiate()`. Start with `using MRIReco` followed by `s = MRIReco.ui(port=8080)`. For the dedicated UI environment, follow [the standalone instructions](README.md).
3. Verify the actual port, engine identity, Julia version and device under **Server**. Test a practice phantom in CPU reference mode and then with CUDA preferred. Confirm the reported device after completion. CPU fallback remains available.
4. Reopen a copy of a [project](projects.md). Check the recorded engine and settings before replay. Version 3 persists optional map controls and ordered map digests. Older versions of this UI may reject those optional fields. Earlier recipes without map settings keep their original behavior. Never edit version numbers to force compatibility.
5. If validation fails, preserve the failed run separately and reopen the previous environment with its original input copies.

## Supported scope

| Workflow | Limits |
| --- | --- |
| Local browser | Loopback only, private pairing, one controlling tab. Reload can recover a running job and revision-matched comparison. Closing Julia stops the server. |
| Siemens | Unpacked VD/VE RAID, measured channels, selected groups, validated grids and externally verified coordinates. A Pulseq name by itself cannot identify an ADC trajectory. |
| MRD and arrays | See [content detection](input-probes.md), [k-space inputs](kspace.md) and [3D requirements](volume-validation.md). Headerless arrays need explicit semantics. |
| Reconstruction | Direct and RSS, compatible CG-SENSE and CS-TV, calibrated and field-corrected cases with explicit checks. Review [echo maps](echo-maps.md) before using multi-echo corrections. |
| Device | CPU reference, optional CUDA on tested configurations. Host input, export, geometry and some calibration work still run on CPU. Other accelerators have no validation here. |
| Exclusions | Remote or multi-user service, clinical interpretation, relaxation fitting, automatic patient anonymization, arbitrary vendor binaries and automatic inference of unmeasured gradient delays. |

## Troubleshooting

- **Not paired** — Run `MRIReco.pairing_url(s)` from the launching Julia session. Open the returned link locally once. A plain port URL in another tab cannot establish ownership.
- **Read-only session** — Release control from the first tab, then take it in the second. Wait for the current job after a network interruption. Avoid submitting the same acquisition again.
- **No matching coordinates** — Check ADC count, orientation, units, source format and sample order. Use the manual file picker for nonstandard names or multiple candidates. See [the walkthrough](guided-reconstruction.md).
- **Map rejected** — Check the suffix, header, units, sign, echo reference, channel IDs and normalized coil power. Use the same pose and grid across the train. Recover the exact original sidecars for replay.
- **Memory warning** — Check [resource settings](compute.md). Stop unrelated jobs or explicitly select a smaller group. A buffer estimate excludes compilation and some library allocations.
- **Missing output** — Confirm an output format was enabled, wait for **Saved** and check the source directory. Keep space for staging and final files. Avoid changing files during reconstruction.

## Accessibility and verification

Use Tab and Shift+Tab to navigate, Enter or Space to activate and Escape to dismiss dialogs. The sidebar has a labeled toggle. Inspect numerical sampling evidence as well as plots. Tested paths include a narrow 390 × 844 viewport, keyboard activation, focus restoration, two tabs, reload and reconnect. These checks do not certify WCAG conformance. Firefox 162.0.1 also passed the session recovery scenario on Windows. Screen-reader interpretation of plots, alternate operating systems and independent usability studies remain outside the validation.

See [the verification record](verification.md) and [dependency notices](notices.md). Publication requires a separate decision.
