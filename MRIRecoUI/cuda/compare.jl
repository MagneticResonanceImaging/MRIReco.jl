# One private pipe per board. No path or scanner header enters this process.
include("environment.jl")
use_cuda_environment()
import CUDA
include("../src/delta.jl")
CUDA.functional() || exit(1)
CUDA.allowscalar(false)
function process_planes()
    while !eof(stdin)
        n = read(stdin,Int64)
        0<n<=16_777_216 || return
        phase = read(stdin,UInt8)==1
        a,b = read(stdin,Float32),read(stdin,Float32)
        input() = CUDA.CuArray(read!(stdin,Vector{ComplexF32}(undef,n)))
        result = delta(input(),input(),a,b,phase)
        write(stdout,Array(result))
        flush(stdout)
    end
end
process_planes()
