# Optional high-water mark for the active stream-ordered CUDA.jl allocator.
function peak_meter()
    try
        mod = parentmodule(CUDA.used_memory)
        pool = mod.device_pool(CUDA.device()).pool
        attr = mod.MEMPOOL_ATTR_USED_MEM_HIGH
        reset = () -> mod.attribute!(pool,attr,UInt64(0))
        peak = () -> Int(mod.attribute(UInt64,pool,attr))
        reset()
        peak()
        return reset,peak
    catch
        return ()->nothing, ()->missing
    end
end
