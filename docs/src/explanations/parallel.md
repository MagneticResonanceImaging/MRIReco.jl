# [Parallel Execution](@id parallel-execution)

An iterative reconstruction of MRIReco.jl is a problem of [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl). The problem consists of independent subproblems: the slices and repetitions, and depending on the reconstruction type also the echoes and coils, are reconstructed separately, see the reconstruction types in [Reconstruction as an Inverse Problem](@ref inverse-problem). TomographicProblems.jl solves the subproblems and runs those along some of these dimensions in parallel tasks.

## What Runs in Parallel

The reconstruction types run the subproblems of different repetitions and, for two-dimensional encoding, of different slices in parallel. The other independent subproblems, such as the echoes of `"standard"`, run one after another within the task of their slice and repetition:

| Data | Independent subproblems | Run in parallel |
|:---|:---|:---|
| 2D encoding (several slices) | repetitions, slices, and the echoes and coils that the reconstruction type separates | repetitions, slices |
| 3D encoding (one volume) | repetitions, and the echoes and coils that the reconstruction type separates | repetitions |

The reason is that a reconstruction builds its operators, such as the encoding operator with its NFFT plan, once per repetition and slice, and the echoes and coils of a slice share them. A task that has its own operators can run in parallel to the others; tasks that share operators with buffers cannot.

Within a subproblem, the operators can run in parallel as well: a block-diagonal operator, such as the encoding of all echoes in `"multiEcho"`, applies its blocks in parallel tasks. These tasks are independent of the setting `scheduler` below.

## Choosing the Scheduler

The setting `scheduler` decides how the parallel subproblems run:

- `nothing`, the default, runs them in parallel tasks on the CPU and one after another on the GPU.
- `:serial` runs them one after another.
- `:dynamic`, `:static`, `:greedy` or a scheduler object of [OhMyThreads.jl](https://github.com/JuliaFolds2/OhMyThreads.jl), such as `DynamicScheduler(; ntasks = 4)`, run them in parallel with that scheduler. `using MRIReco` loads the schedulers.

Parallel tasks need several Julia threads, for example `julia --threads=auto`. With one thread, the tasks run one after another. The result is the same with every scheduler up to rounding errors. These can vary from run to run, with one thread as with several, because FFTW chooses its algorithms by measuring their speed.

## Operators of Your Own

Objects of your own that a reconstruction takes, such as a sparsifying transform in `sparseTrafo` or in `Transformed(W, L1(λ))`, the operators of `CustomEncodingParameters` or the denoiser of `PlugAndPlay`, are used as they are by all subproblems that run in parallel. They have to be safe to use from several tasks at the same time, which is not the case for operators that keep buffers, such as `WaveletOp`. For such objects, there are two alternatives:

- Build them for each subproblem: an entry of `sparseTrafo` can be a function `(S, reconSize) -> W`, and `penalties` can be parameters of your own, see [`AbstractPenaltyParameters`](@ref). MRIReco calls them for each subproblem, with the storage type `S` of the reconstruction and the image size, like it builds a transform given by name, such as `"Wavelet"`.
- Run the subproblems one after another with `scheduler = :serial`.

[Use a Custom Sparsifying Transform](@ref custom-transform) shows both.

A reconstruction type of your own chooses which dimensions it separates and which of them run in parallel, see [Add an Iterative Reconstruction Type](@ref own-reconstruction).
