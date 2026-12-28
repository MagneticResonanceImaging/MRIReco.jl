# Dependencies and assets · MRIRecoUI 0.1.0

The repository [license](../LICENSE.md) contains the MRIReco.jl copyright and permission notice. Keep it with source distributions. The Siemens stream reader and conversion adapter identify their MRIFiles source revision in the source headers.

| Component | Use | Where to check notices |
| --- | --- | --- |
| MRIReco, MRIFiles, MRICoilSensitivities | Reconstruction, file handling and calibration | Package LICENSE.md files |
| Bonito, HTTP, JSON | Browser content, local transport and data exchange | Bonito LICENSE, HTTP and JSON LICENSE.md including component notices |
| HDF5, JLD2, CodecZlib, ZipArchives | Numeric input, outputs, compression and archive handling | HDF5 LICENSE.txt, JLD2 and CodecZlib LICENSE.md, ZipArchives LICENSE |
| FFTW.jl | Julia FFT interface | Package LICENSE and the notices for the selected native FFT provider |
| CUDA.jl | Optional CUDA execution | Package LICENSE.md and the licenses of installed CUDA libraries and drivers |
| Julia standard libraries | Linear algebra, hashing, randomness and sockets | Julia distribution and bundled library notices |
| Playwright Core and Chromium | Optional browser tests | Installed test tools and browser notices |

The direct external Julia packages above carry MIT-style notices in the local checkout or package depot. Native artifacts and transitive dependencies have separate terms. This source-only UI uses Julia package resolution and does not bundle those binaries. Before packaging a binary distribution, inventory the resolved artifacts and retain their license files. Use `Pkg.status(mode=Pkg.PKGMODE_MANIFEST)` in each active environment to identify exact versions.

The workspace uses local JavaScript, CSS, inline SVG and generated canvas plots. The lessons generate synthetic data. Real scans, clinical logos, external map examples derived from patients and private project files are excluded. Keep Playwright, browser installations, local Julia manifests, runtime caches and validation data outside a source contribution.
