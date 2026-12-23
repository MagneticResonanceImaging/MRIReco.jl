# # [Use a Custom Sparsifying Transform](@id custom-transform)
#
# The iterative reconstructions can apply a penalty of `params[:penalties]` to a transform of the image instead of the
# image itself, as described in [Reconstruction as an Inverse Problem](@ref inverse-problem). For the wavelet transform,
# `params[:sparseTrafo] = "Wavelet"` selects it by name. Any other transform `W` takes the place of the name, and
# the penalty becomes `Transformed(W, L1(λ))` of
# [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl), the penalty
# $\lambda \lVert \mathbf{W}\mathbf{x} \rVert_1$, for an operator `W` of
# [LinearOperatorCollection.jl](https://github.com/JuliaImageRecon/LinearOperatorCollection.jl) or an operator of your
# own, which [LinearOperators.jl](https://jso.dev/LinearOperators.jl/stable/) helps to build. `using MRIReco` loads
# these packages. The example reconstructs a phantom from 48 simulated radial profiles, too few for a good
# reconstruction without regularization, with ADMM and an $\ell_1$ regularization of the transformed image:

using MRIReco, MRISimulation, Wavelets, FFTW, CairoMakie
using ImageUtils: shepp_logan

N = 128
image = shepp_logan(N)
simParams = Dict{Symbol, Any}()
simParams[:trajName] = "Radial"
simParams[:numProfiles] = 48
simParams[:numSamplingPerProfile] = 2N
acqData = simulation(image, simParams)

params = Dict{Symbol, Any}()
params[:reco] = "standard"
params[:reconSize] = (N, N)
params[:solver] = ADMM
params[:vary_rho] = :balance
params[:iterations] = 50
params[:normalizeReg] = MeasurementBasedNormalization()
params[:penalties] = [L1(0.01)]
params[:sparseTrafo] = "Wavelet"
imageWavelet = reconstruction(acqData, params)
nothing #hide

# ## An Operator of LinearOperatorCollection.jl
#
# The operators of LinearOperatorCollection.jl take the complex element type of the data, `ComplexF64` here, and the
# image size. `"Wavelet"` is `WaveletOp` with its default wavelet, Daubechies 2 of
# [Wavelets.jl](https://github.com/JuliaDSP/Wavelets.jl). The Haar wavelet suits the piecewise constant phantom
# better:

params[:sparseTrafo] = WaveletOp(ComplexF64; shape = (N, N), wt = wavelet(WT.haar))
imageHaar = reconstruction(acqData, params)
nothing #hide

# An operator given like this is used by all subproblems of the reconstruction. The data here are a single slice and
# repetition, one subproblem; for data with several, see [Operators and Parallel Subproblems](@ref) below.

# The transform can also be written into the penalty directly, which gives the same image:

delete!(params, :sparseTrafo)
params[:penalties] = [Transformed(WaveletOp(ComplexF64; shape = (N, N), wt = wavelet(WT.haar)), L1(0.01))]
reconstruction(acqData, params) ≈ imageHaar

# ## An Operator of Your Own
#
# The operator takes the image as a vector of length `prod(params[:reconSize])`. A matrix `M` becomes such an
# operator with `LinearOperator(M)`. `LinearOperator(T, nrows, ncols, symmetric, hermitian, prod!, tprod!, ctprod!)`
# builds one from functions that compute the product and the product with the adjoint in place. As an example, the 2D
# discrete cosine transform of FFTW.jl gives the same result as `DCTOp` of LinearOperatorCollection.jl:

function dctOperator(N)
    prod!(res, x) = (res .= vec(dct(reshape(x, N, N))))
    ctprod!(res, y) = (res .= vec(idct(reshape(y, N, N))))
    return LinearOperator(ComplexF64, N * N, N * N, false, false, prod!, nothing, ctprod!)
end

params[:penalties] = [Transformed(dctOperator(N), L1(0.01))]
imageDCT = reconstruction(acqData, params)
params[:penalties] = [Transformed(DCTOp(ComplexF64; shape = (N, N)), L1(0.01))]
reconstruction(acqData, params) ≈ imageDCT

# ## Reconstructions of Several Images
#
# The reconstruction types `"multiEcho"`, `"multiCoilMultiEcho"` and `"multiCoilMultiEchoSubspace"` solve for the
# images of all echoes, or of all basis functions, at once. A transform still acts on one image. A name is built for
# each image; operators are given as a vector with one operator per image, and MRIReco applies each to its image.
# The vector belongs to one penalty, so for the first penalty it is nested in the vector of the penalties. MRIReco
# checks the number and the size of the operators. Here for two echoes of simulated multi-echo data:

simParamsME = Dict{Symbol, Any}(:simulation => "fast", :trajName => "Cartesian", :numProfiles => 64,
                                :numSamplingPerProfile => 64, :r2map => 20.0 * ones(64, 64),
                                :T_echo => [2e-2, 4e-2], :seqName => "ME", :refocusingAngles => Float64[pi, pi])
acqDataME = simulation(shepp_logan(64), simParamsME)
haarOp() = WaveletOp(ComplexF64; shape = (64, 64), wt = wavelet(WT.haar))
paramsME = Dict{Symbol, Any}(:reco => "multiEcho", :reconSize => (64, 64), :solver => ADMM, :iterations => 10,
                             :penalties => [L1(0.01)], :sparseTrafo => [[haarOp(), haarOp()]])
imageME = reconstruction(acqDataME, paramsME)
size(imageME)

# ## Operators and Parallel Subproblems
#
# The slices and repetitions of the data are separate subproblems that run in parallel tasks by default, see
# [Parallel Execution](@ref parallel-execution). An operator given as an object is used by all of them, while a name
# such as `"Wavelet"` is built for each. `WaveletOp` keeps buffers and is not safe to use from several tasks at once.
# Instead of the operator, a function can build it: MRIReco calls it for each image and subproblem with the storage
# type `S` of the reconstruction and the image size, like a name. For the multi-echo data, this gives the same image
# as the two operators above:

haar(S, reconSize) = WaveletOp(eltype(S); shape = reconSize, wt = wavelet(WT.haar), S)
reconstruction(acqDataME, merge(paramsME, Dict{Symbol, Any}(:sparseTrafo => haar))) ≈ imageME

# The penalties can be built in the same way, with a function `(S, reconSize) -> penalties` in `:penalties`, for
# example for `Transformed(W, L1(λ))` with an operator `W` that keeps buffers. Alternatively, `:scheduler => :serial`
# runs the subproblems one after another, so that they can use the same operators.
#
# ## Transforms That Are Not Orthonormal
#
# How the solvers handle a transformed penalty differs. ADMM, which this guide
# uses, and SplitBregman take the transform separately: they introduce a separate variable for the transformed image
# and apply the proximal map of the term to it, so they work with any linear transform. FISTA, POGM and OptISTA get
# the term and the transform combined in a `TransformedRegularization` of
# [RegularizedLeastSquares.jl](https://juliaimagerecon.github.io/RegularizedLeastSquares.jl/stable/), whose proximal
# map applies the proximal map of the term to the transform coefficients and transforms the result back with the
# adjoint. This is correct for orthonormal transforms, whose adjoint is their inverse, such as the wavelets and the
# DCT above, but not for others. With the finite differences of `GradientOp`, the $\ell_1$ term becomes the
# anisotropic total variation, which ADMM handles as intended, while FISTA diverges, as the largest magnitudes of the
# two images show:

params[:penalties] = [Transformed(GradientOp(ComplexF64; shape = (N, N)), L1(0.01))]
imageGradient = reconstruction(acqData, params)
params[:solver] = FISTA
imageGradientFISTA = reconstruction(acqData, params)
params[:solver] = ADMM
maximum(abs, imageGradient), maximum(abs, imageGradientFISTA)

# The penalty `TV` computes the same total variation with its own proximal map and needs no transform. For ADMM and
# SplitBregman, their docstrings in RegularizedLeastSquares.jl recommend the $\ell_1$ term with `GradientOp` instead;
# here both give almost the same image. As in [Iterative Reconstruction](@ref iterative-reconstruction), `TV` gets more
# inner iterations than by default:

params[:penalties] = [TV(0.01; dims = (:x, :y), iterationsTV = 50)]
imageTV = reconstruction(acqData, params)
nothing #hide

# The figure compares the five reconstructions by the normalized root mean squared deviation from the phantom. Since
# the phantom is piecewise constant, the Haar wavelet and the finite differences represent it with few coefficients,
# and the cosines of the DCT with many, so that the DCT does not improve this reconstruction:

deviation(x) = round(nrmsd(image, abs.(x[:, :, 1, 1, 1, 1])), sigdigits = 2)
images = [imageWavelet => "Daubechies 2", imageHaar => "Haar", imageDCT => "DCT",
          imageGradient => "Finite differences", imageTV => "Total variation"]
fig = Figure(size = (1000, 260))
for (i, (x, title)) in enumerate(images)
    ax = Axis(fig[1, i], title = "$title\nNRMSD $(deviation(x))", aspect = DataAspect(), yreversed = true)
    heatmap!(ax, abs.(x[:, :, 1, 1, 1, 1])', colormap = :grays)
    hidedecorations!(ax)
end
fig
