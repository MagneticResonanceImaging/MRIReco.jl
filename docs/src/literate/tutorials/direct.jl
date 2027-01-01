# # [Direct Reconstruction](@id direct-reconstruction)
#
# This tutorial reconstructs an image from fully sampled Cartesian k-space data that was acquired with eight receive
# coils. It reads the data from a file, reconstructs one image per coil and combines the coil images into a single
# image.
#
# The data is one slice of a knee dataset from [mridata.org](http://mridata.org), stored in the
# [ISMRMRD](https://ismrmrd.readthedocs.io/) format. It belongs to the documentation data of MRIReco.jl, which
# `ensure_artifact_installed` downloads from [Zenodo](https://doi.org/10.5281/zenodo.24178206) on first use and keeps
# as a Julia artifact. Besides MRIReco, the tutorial needs MRIFiles to read the file and CairoMakie for the plots.

using MRIReco, MRIFiles, CairoMakie

using Pkg.Artifacts
artifacts = joinpath(pkgdir(MRIReco), "docs", "Artifacts.toml")
datadir = ensure_artifact_installed("MRIRecoDocsData", artifacts; io = devnull)
filename = joinpath(datadir, "knee_3dFSE_slice170.h5")
nothing #hide

# ## Raw Data and Acquisition Data
#
# MRIReco uses two data types for measured data, both defined in MRIBase. A [`RawAcquisitionData`](@ref) object holds
# the data as it is stored in the file: the parameters from the file header and a list of profiles, each with the
# samples of one readout from all coils.

rawData = RawAcquisitionData(ISMRMRDFile(filename))
length(rawData.profiles), size(rawData.profiles[1].data)

# The file contains 320 profiles, each with 320 samples from 8 coils. For the reconstruction, the profiles are
# converted into an [`AcquisitionData`](@ref) object. It sorts the k-space data by contrast, slice and repetition and
# stores the sampling trajectory:

acqData = AcquisitionData(rawData)
encodingSize(acqData), numChannels(acqData)

# ## Reconstructing the Coil Images
#
# [`reconstruct`](@ref) takes the name of a reconstruction. `"direct"` selects a direct reconstruction, which for
# Cartesian data is an inverse fast Fourier transform. For non-Cartesian data, it applies density compensation and the
# adjoint of a nonuniform fast Fourier transform instead, as in [Getting Started](@ref). The settings of the
# reconstruction are keywords, here the size of the image, which by default is the encoding size of the data:

coilImages = reconstruct("direct", acqData; reconSize = (320, 320))
size(coilImages)

# ## The Image as a Tomogram
#
# The reconstruction returns a `Tomogram` of [Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl), the
# image type that MRIReco.jl shares with other tomographic packages, such as those for magnetic particle imaging and
# computed tomography. A tomogram is an array together with its domain: the names of its dimensions and, for the
# spatial ones, a grid in physical space, so that every voxel has a position, here in millimeters. It can be used like
# an array, and indexing keeps the domain. The functions of Tomograms.jl, which `using MRIReco` loads, read the
# domain:

dims(coilImages)

# Every reconstruction returns these six dimensions: x, y and z, then the echoes, the coils and the repetitions. The
# direct reconstruction keeps one image per coil, so the coil dimension has length 8. The grid of the spatial
# dimensions holds the voxel size and the field of view from the data:

voxelsize(geometry(coilImages))

# The voxels are 0.5 mm wide in the slice. Along z, the voxel size is the thickness of the slice, which the file gives
# as the third entry of its field of view. This slice was taken from a 3D acquisition, so that entry is the extent
# of the whole volume, 153.6 mm.
#
# A tomogram can also carry metadata of your own: `withmeta(coilImages, (subject = "s01",))` returns the image with
# this metadata, without copying the data, and `meta` reads it back.
#
# [Data Model](@ref data-model) describes the dimensions in more detail, and the
# [documentation of Tomograms.jl](https://JuliaImageRecon.github.io/Tomograms.jl/dev) the image type and its
# functions.
#
# ## Plotting the Coil Images
#
# We plot the images with the following function:

function showimages(images, titles; columns = length(images))
    fig = Figure(size = (300 * columns, 310 * cld(length(images), columns)))
    for (i, (image, title)) in enumerate(zip(images, titles))
        ax = Axis(fig[fldmod1(i, columns)...], title = title,
                  aspect = DataAspect(), yreversed = true)
        heatmap!(ax, image', colormap = :grays)
        hidedecorations!(ax)
    end
    return fig
end

showimages([abs.(coilImages[:, :, 1, 1, c, 1]) for c in 1:8],
           ["Coil $c" for c in 1:8], columns = 4)

# Each coil is most sensitive to the tissue close to it, so the coil images differ in brightness. In this slice, coil 6
# contributes mostly noise.
#
# ## Combining the Coil Images
#
# A common way to combine the coil images is the root sum of squares
# ```math
# I(\mathbf{r}) = \sqrt{\sum_{c} |I_c(\mathbf{r})|^2},
# ```
# where $I_c$ is the image of coil $c$. It does not need the coil sensitivities.

combinedImage = sqrt.(sum(abs2, coilImages, dims = 5))
showimages([combinedImage[:, :, 1, 1, 1, 1]], ["Root sum of squares"])

# ## Next Steps
#
# - [Iterative Reconstruction](@ref iterative-reconstruction) shows how to reconstruct undersampled data.
# - [Multi-Coil Reconstruction](@ref multicoil-reconstruction) uses the coil sensitivities to reconstruct a single
#   image from the undersampled data of all coils.
# - [Data Model](@ref data-model) explains what `RawAcquisitionData` and `AcquisitionData` contain and how k-space
#   data and images are laid out.
# - [Select and Prepare Profiles](@ref prepare-profiles) shows how to remove noise and calibration readouts from raw
#   data before the conversion, and [Create AcquisitionData from Arrays](@ref acqdata-from-arrays) how to reconstruct
#   data that MRIFiles cannot read.
# - [Reconstructions](@ref reconstructions) describes the reconstructions and their settings, and the API reference
#   describes [`reconstruct`](@ref) and the functions for reading files in
#   [MRIFiles](../../API/MRIFiles.md).
