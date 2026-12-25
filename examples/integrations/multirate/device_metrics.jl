# Shared by the two opt-in benchmark drivers. Pool counters cover this process
# only. Neither driver's pool includes all allocations by native libraries.
using AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra
if first(ARGS) == "amdgpu"
    using AMDGPU
    AMDGPU.functional() || error("AMDGPU unavailable")
    AMDGPU.allowscalar(false)
    const TARGET = compute_device(ROCArray(zeros(Float32, 1)))
    const HIP = AMDGPU.HIP
    const POOL = AMDGPU.Mem.pool_create(AMDGPU.device())
    fence!() = AMDGPU.synchronize()
    pool_used() = HIP.attribute(UInt64, POOL, HIP.hipMemPoolAttrUsedMemCurrent)
    reset_peak!() = HIP.attribute!(POOL, HIP.hipMemPoolAttrUsedMemHigh, UInt64(0))
    peak_used() = HIP.attribute(UInt64, POOL, HIP.hipMemPoolAttrUsedMemHigh)
    marker(stream) = HIP.HIPEvent(stream; do_record=false, timing=true)
    mark!(event, stream) = HIP.record(event)
    await_marker!(event) = HIP.synchronize(event)
    seconds(a, b) = HIP.elapsed(a, b)
    function profile_range!(run!::F, folder, label) where {F}
        ccall((:roctxRangePushA, "librocprofiler-sdk-roctx.so"), Cint, (Cstring,), label)
        try
            run!()
        finally
            ccall((:roctxRangePop, "librocprofiler-sdk-roctx.so"), Cint, ())
        end
    end
    @show AMDGPU.device() Base.pkgversion(AMDGPU)
elseif first(ARGS) == "cuda"
    using CUDA
    CUDA.functional() || error("CUDA unavailable")
    CUDA.allowscalar(false)
    const TARGET = compute_device(CuArray(zeros(Float32, 1)))
    const POOL = CUDA.memory_pool(CUDA.device())
    fence!() = CUDA.synchronize()
    pool_used() = CUDA.attribute(UInt64, POOL, CUDA.MEMPOOL_ATTR_USED_MEM_CURRENT)
    reset_peak!() = CUDA.attribute!(POOL, CUDA.MEMPOOL_ATTR_USED_MEM_HIGH, UInt64(0))
    peak_used() = CUDA.attribute(UInt64, POOL, CUDA.MEMPOOL_ATTR_USED_MEM_HIGH)
    marker(stream) = CUDA.CuEvent()
    mark!(event, stream) = CUDA.record(event, stream)
    await_marker!(event) = CUDA.synchronize(event)
    seconds(a, b) = CUDA.elapsed(a, b)
    # Expand CUDA's macro only in the CUDA project.
    include("cuda/activity.jl")
    @show CUDA.name(CUDA.device()) Base.pkgversion(CUDA)
else
    error("select amdgpu or cuda")
end

FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
@show VERSION TARGET Threads.nthreads()

function begin_pool!()
    GC.gc(true)
    fence!()
    reset_peak!()
    return pool_used()
end

function record!(file, row)
    open(file, "a") do io
        iszero(filesize(io)) && println(io, join(keys(row), ','))
        println(io, join(values(row), ','))
    end
end

function quantiles(samples)
    times = sort(samples)
    n = length(times)
    median_ns = (times[cld(n, 2)] + times[fld(n, 2) + 1]) / 2
    return (; median_ns, p95_ns=times[cld(95n, 100)], p99_ns=times[cld(99n, 100)],
        max_ns=last(times))
end
