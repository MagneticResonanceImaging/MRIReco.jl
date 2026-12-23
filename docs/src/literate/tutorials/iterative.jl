# # [Iterative Reconstruction](@id iterative-reconstruction)
#
# Acquiring fewer k-space samples shortens the scan, but a direct reconstruction of undersampled data shows artifacts.
# An iterative reconstruction instead searches for the image that agrees best with the measured samples, and it can
# use prior knowledge about the image. This tutorial undersamples single-coil data and compares the direct
# reconstruction with the iterative reconstruction type `"standard"`.
#
# Besides MRIReco, the tutorial needs MRIFiles to read the data, MRISampling to undersample it and CairoMakie for the
# plots. We use the same plotting function as in [Direct Reconstruction](@ref direct-reconstruction).

using MRIReco, MRIFiles, MRISampling, CairoMakie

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
nothing #hide

# ## Loading the Data
#
# The data is a simulated single-coil dataset of a brain image with 256 × 256 pixels, fully sampled on a Cartesian
# grid. The file belongs to the documentation data, which is downloaded as in
# [Direct Reconstruction](@ref direct-reconstruction). The direct reconstruction of the fully sampled data serves as
# the reference. Of the six dimensions of the reconstructed image, we keep x and y and take the magnitude:

using Pkg.Artifacts
artifacts = joinpath(pkgdir(MRIReco), "docs", "Artifacts.toml")
datadir = ensure_artifact_installed("MRIRecoDocsData", artifacts; io = devnull)
filename = joinpath(datadir, "acqDataBrainSim100.h5")
acqData = AcquisitionData(ISMRMRDFile(filename))

params = Dict{Symbol, Any}()
params[:reco] = "direct"
params[:reconSize] = (256, 256)
referenceImage = abs.(reconstruction(acqData, params)[:, :, 1, 1, 1, 1])
nothing #hide

# ## Undersampling
#
# To simulate an acquisition that is three times faster,
# [`sample_kspace`](@ref sample_kspace(::AcquisitionData, ::Any, ::AbstractString)) keeps about a third of the
# profiles. They are chosen by variable-density Poisson-disk sampling, which samples the center of k-space more densely
# than the outer parts, and the seed makes this random choice reproducible. The result is a new `AcquisitionData`
# object that stores the indices of the kept samples in `subsampleIndices`:

acqDataSub = sample_kspace(acqData, 3.0, "vdPoisson", seed = 1234)

samplingMask = zeros(256, 256)
samplingMask[acqDataSub.subsampleIndices[1]] .= 1
nothing #hide

# The direct reconstruction treats the missing samples as zeros, which causes aliasing artifacts. We measure the
# deviation from the reference with [`nrmsd`](@ref), the normalized root mean squared deviation:

directImage = abs.(reconstruction(acqDataSub, params)[:, :, 1, 1, 1, 1])
deviation(image) = round(nrmsd(referenceImage, image), sigdigits = 2)
showimages([referenceImage, samplingMask, directImage],
           ["Fully sampled", "Sampling mask",
            "Direct, NRMSD $(deviation(directImage))"])

# ## Iterative Reconstruction
#
# The reconstruction type `"standard"` solves the regularized least-squares problem
# ```math
# \underset{\mathbf{x}}{\operatorname{argmin}} \;
# \frac{1}{2}\lVert \mathbf{E}\mathbf{x} - \mathbf{b} \rVert_2^2 + \mathrm{R}(\mathbf{x}),
# ```
# where $\mathbf{b}$ contains the measured samples, the encoding operator $\mathbf{E}$ maps an image $\mathbf{x}$ to
# these samples, here by a Fourier transform followed by the undersampling, and $\mathrm{R}$ is a regularization term.
# The regularization terms, such as `L2` and `TV`, come from
# [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl), which states and solves the
# problem, and the solvers from
# [RegularizedLeastSquares.jl](https://juliaimagerecon.github.io/RegularizedLeastSquares.jl/stable/); `using MRIReco`
# loads both.
#
# We first use CGNR, the conjugate gradient method applied to the normal equations, with a small $\ell_2$
# regularization, which penalizes $\lVert \mathbf{x} \rVert_2^2$ with a weight set by λ:

params = Dict{Symbol, Any}()
params[:reco] = "standard"
params[:reconSize] = (256, 256)
params[:solver] = CGNR
params[:penalties] = [L2(1e-3)]
params[:iterations] = 20
imageL2 = abs.(reconstruction(acqDataSub, params)[:, :, 1, 1, 1, 1])
showimages([referenceImage, directImage, imageL2],
           ["Fully sampled", "Direct, NRMSD $(deviation(directImage))",
            "CGNR and ℓ2, NRMSD $(deviation(imageL2))"])

# The result is practically the same as the direct reconstruction. The data term only involves the measured samples,
# and the $\ell_2$ term prefers small values, so the missing samples stay zero. To fill them in, the regularization
# has to describe the image better.
#
# ## Total Variation
#
# Total variation (TV) regularization, which penalizes $\operatorname{TV}(\mathbf{x})$ with a weight set by λ, favors
# images that consist of regions with constant intensity, like this simulated brain. We solve the problem with ADMM,
# which is also the default solver. So that ADMM converges within 50 iterations for every λ used below, we let it
# adapt its penalty parameter `rho` with `vary_rho = :balance` and use more inner iterations for the TV term than by
# default, `iterationsTV = 50`. With `MeasurementBasedNormalization`, λ is scaled with the magnitude of the data,
# so that the same value works for data of different scale:

params[:solver] = ADMM
params[:vary_rho] = :balance
params[:penalties] = [TV(0.03; dims = (:x, :y), iterationsTV = 50)]
params[:normalizeReg] = MeasurementBasedNormalization()
params[:iterations] = 50
imageTV = abs.(reconstruction(acqDataSub, params)[:, :, 1, 1, 1, 1])
showimages([referenceImage, directImage, imageTV],
           ["Fully sampled", "Direct, NRMSD $(deviation(directImage))",
            "TV, NRMSD $(deviation(imageTV))"])

# The TV reconstruction removes most of the artifacts.
#
# ## Choosing λ
#
# The weight λ balances the agreement with the measured samples against the regularization. The larger it is, the
# smoother the image becomes, and if it is too large, details are lost:

lambdas = [0.003, 0.03, 0.3]
images = map(lambdas) do λ
    params[:penalties] = [TV(λ; dims = (:x, :y), iterationsTV = 50)]
    abs.(reconstruction(acqDataSub, params)[:, :, 1, 1, 1, 1])
end
showimages(images, ["λ = $λ, NRMSD $(deviation(image))"
                    for (λ, image) in zip(lambdas, images)])

# Because the simulated data contains no noise, even λ = 0.003 gives an image similar to λ = 0.03, while λ = 0.3
# loses details. Measured data contains noise, and a small λ leaves more of it in the image. The best value depends
# on the data, its noise and the undersampling, so it is usually found by comparing several reconstructions.
#
# ## Several Penalties and Constraints
#
# A penalty is a term of the objective, which the solver weighs against the agreement with the data. A constraint
# restricts the image to a set, for example `RealProjection()` to real values, and holds regardless of λ. The
# penalties are a vector, and the solvers ADMM and SplitBregman take any number of them. `:sparseTrafo` gives one
# entry per penalty, here no transform for TV and the wavelet transform for an $\ell_1$ penalty. All solvers take
# constraints; CGNR takes only `RealProjection()` and `PositiveProjection()` and applies them once, after its last
# iteration:

params[:penalties] = [TV(0.03; dims = (:x, :y), iterationsTV = 50), L1(0.01)]
params[:sparseTrafo] = ["", "Wavelet"]
params[:constraints] = [RealProjection()]
reconstructed = reconstruction(acqDataSub, params)
imageCombined = abs.(reconstructed[:, :, 1, 1, 1, 1])
showimages([referenceImage, imageTV, imageCombined],
           ["Fully sampled", "TV, NRMSD $(deviation(imageTV))",
            "TV, wavelet, real, NRMSD $(deviation(imageCombined))"])

# The constraint holds exactly:

all(isreal, reconstructed)

# ## Next Steps
#
# - [Reconstruction as an Inverse Problem](@ref inverse-problem) explains the problem in more detail, with the weighting
#   of the samples and the normalization of λ. The documentation of
#   [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl) describes the regularization
#   terms and constraints, and that of
#   [RegularizedLeastSquares.jl](https://juliaimagerecon.github.io/RegularizedLeastSquares.jl/stable/) the solvers.
# - With several coils, `"standard"` reconstructs the image of each coil separately.
#   [Multi-Coil Reconstruction](@ref multicoil-reconstruction) shows how the reconstruction type `"multiCoil"`
#   uses the coil sensitivities to reconstruct a single image from all coils.
# - With several echoes, `"standard"` reconstructs each echo on its own.
#   [Multi-Echo Reconstruction](@ref multiecho-reconstruction) shows how the reconstruction type `"multiEcho"`
#   reconstructs them jointly.
# - [Undersample k-Space](@ref undersample-kspace) shows how to choose and reproduce a sampling pattern, and
#   [Use a Custom Sparsifying Transform](@ref custom-transform) how to apply the regularization to other transforms
#   of the image.
# - [Parallel Execution](@ref parallel-execution) describes which parts of a reconstruction run in parallel.
# - [Reconstruction Parameters](@ref reconstruction-parameters) lists the keys of the parameter dictionary, and the API
#   reference describes [`reconstruction`](@ref) and
#   [`sample_kspace`](@ref sample_kspace(::AcquisitionData, ::Any, ::AbstractString)).
