# MRIRecoUI 0.1.0 verification record

Test environment on 2026-12-28 — Windows x64, Julia 1.13.5, MRIReco 0.9.2 and NVIDIA GeForce RTX 4060. Browser checks ran with Playwright Core and Chromium 159.0.8154.113. The integrated checkout supplies RecoPlan. Standalone checks also exercise the compatibility path. The test groups use separate Julia sessions where needed.

| Scope | Observed result |
| --- | --- |
| Synthetic calibration | Imported normalized sensitivity maps and two separate field CSV files produced a CS-TV series with three recorded digests. Invalid IDs, power, axes, timing, sign and units were tested separately. |
| Browser | Verified two reloads during reconstruction, connection loss twice, control transfer, one job serial, comparison recovery, narrow layout, keyboard navigation, field settings and project capture. The UTE path opened the CS-TV settings after RSS. |


## Candidate checks

Windows x64 with Julia 1.13.5 passed 23 integrated launcher assertions from a separate checkout with a newly resolved environment and cached packages. Julia 1.10.14 with Bonito 4.2.0 passed 18 applicable integrated launcher checks in a separate environment. Standalone groups passed 37 workspace and Bruker assertions, 46 sampling and project assertions, 15 plan checks and 21 solver reference assertions. The native sampling and spin echo comparison passed six assertions in a separate environment. The integrated numerical run passed 30 checks with the RTX 4060. The registered neighbor filter had a CPU to CUDA relative L2 difference of 2.03 × 10⁻⁷ or less on the small synthetic reference. These counts overlap across configurations.

Chromium exercised the five-echo lab, the experimental ADMM prior and project replay. Firefox 162.0.1 exercised keyboard navigation, narrow layout, repeated reconnection and control transfer. Network interception rejected external requests. These are scripted checks. Independent usability testing, screen reader validation and Linux and macOS results remain outstanding. The GitHub workflow is provided for review. Local results do not imply hosted CI success.

Run browser.cjs with MRIUI_WORKSPACE=1 and MRIUI_LAB=1 for the echo lab. For the prior use MRIUI_M20=1 and MRIUI_PNP=1. For Firefox use MRIUI_M23=1 and MRIUI_BROWSER=firefox with the matching Playwright browser installed.

## Repeat on synthetic inputs

From the repository root with dependencies installed, run the following commands.

```sh
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/runtests.jl
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/echo_map_worker.jl
node MRIRecoUI/test/release.cjs
node MRIRecoUI/test/axis-inference.cjs
```

For browser checks, install Playwright Core locally and point `CHROME` to a local Chromium executable. Run `node MRIRecoUI/test/browser.cjs` separately for each row. Set the listed environment variables to 1 and unset the other flags before each run.

| Flags | Scenario |
| --- | --- |
| MRIUI_M21, MRIUI_M22 | Reload during a running phantom, check display cache and settings |
| MRIUI_M23 | Keyboard access, narrow screen, ownership transfer and repeated socket recovery |
| MRIUI_WORKSPACE, MRIUI_M24 | Discover coordinates, validate, reconstruct RSS, review CS-TV, recover pins |
| MRIUI_WORKSPACE, MRIUI_ECHO, MRIUI_M19, MRIUI_F08 | Joint echo reconstruction with a uniform field and project capture |

The optional M24 real-data variant requires an explicitly provided local `MRIUI_UTE_RAW` path to the matching Siemens example and a neighboring `ktraj_data.npz`. It uses temporary working copies. Enable `MRIUI_M24_GPU=1` for CUDA detection. Do not use private acquisitions in public CI. Inspect the temporary directory after abnormal test termination.
