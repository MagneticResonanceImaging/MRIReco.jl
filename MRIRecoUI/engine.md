# Engine identity and compatibility

Open **Server → Reconstruction engine** in a paired tab. The panel shows the Julia and MRIReco versions, launcher type, a short source fingerprint and bundled presets that loaded successfully. In the integrated Julia session, use `MRIReco.ui_status(server).engine`. In a standalone session, use `MRIRecoUI.status(server).engine`.

Two installations with the same package version can contain different reconstruction APIs. **Compatibility mode** means the plan API is missing. Existing reconstruction routes remain available. A preset listed here has passed a loading check only. It may be unsuitable for a particular acquisition, device or set of parameters. This check does not select a reconstruction method.

## What the launcher verifies

- At first use, the UI hashes the MRIReco project file and the relative names and bytes of Julia and TOML files under src, ext and reco_plans. The short identifier in the panel excludes installation paths.
- It checks for the plan API and loads six known presets individually by absolute package path. Browser input cannot add a file or alter the lookup path. The process keeps a fixed reference for its lifetime.
- The worker command passes a signature of the Julia version, MRIReco version, source digest, API availability and loadable preset names. Workers using worker_bootstrap.jl independently resolve MRIReco and compare the full signature before handling input. The separate CUDA discovery process handles no reconstruction data.
- A request naming a preset must match the loadable set on both sides. Existing jobs without a preset still check the engine identity. A mismatch stops the worker before it reads scan data. Restart Julia with the intended project if the source or project has changed.
- SHA-256 detects differences in these files. It does not authenticate packages or compare all transitive dependencies. Load only trusted Julia environments. CUDA availability is checked separately.

## Reproduce the checks

Run from the repository root. Keep the standalone released dependency job separate from the checkout job. The latter develops the UI and checkout together in a temporary project. It leaves the root and standalone project files unchanged.

```sh
julia --startup-file=no --project=. MRIRecoUI/test/engine_launch.jl integrated
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/engine_launch.jl released
julia --startup-file=no MRIRecoUI/test/engine_checkout.jl
julia --startup-file=no --project=MRIRecoUI MRIRecoUI/test/runtests.jl
```

The released job targets the previously resolved MRIReco 0.9.2 without RecoPlan. Review its expectations when updating the released dependency. Set `MRIUI_TEST_OVERLAY=1` to additionally verify the configured CUDA environment in each launcher job. This checks package resolution without requiring a GPU. Run the hardware suite separately on a CUDA machine. For browser verification, set `MRIUI_ENGINE=1` and run `node MRIRecoUI/test/browser.cjs` with playwright-core and CHROME configured. All fixtures are synthetic.

The launcher checks exercise CPU-only startup, matching workers and an intentionally mismatched child process. They do not install CUDA, change the MRIReco algorithms or migrate any reconstruction method.
