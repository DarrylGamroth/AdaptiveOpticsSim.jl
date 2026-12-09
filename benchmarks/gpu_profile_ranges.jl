# Include after selecting BACKEND to mark the same public steps in Nsight or ROCprofiler.
if BACKEND == "cuda"
    import CUDA
    const Accelerator = CUDA
    const DeviceArray = CUDA.CuArray
    const AllocStats = CUDA.CUDACore.alloc_stats
    const NVTX = CUDA.CUDATools.Profile.NVTX
    CUDA.allowscalar(false)
    @eval mark(f, name) = NVTX.@range name f()
    @eval capture(f) = CUDA.@profile external=true f()
elseif BACKEND == "amdgpu"
    import AMDGPU
    const Accelerator = AMDGPU
    const DeviceArray = AMDGPU.ROCArray
    const AllocStats = AMDGPU.alloc_stats
    AMDGPU.allowscalar(false)

    function mark(f, name)
        ccall((:roctxRangePushA, "librocprofiler-sdk-roctx.so"), Cint, (Cstring,), name)
        try
            return f()
        finally
            ccall((:roctxRangePop, "librocprofiler-sdk-roctx.so"), Cint, ())
        end
    end

    function capture(f)
        @assert ccall((:roctxProfilerResume, "librocprofiler-sdk-roctx.so"),
            Cint, (UInt64,), 0) == 0
        try
            return f()
        finally
            @assert ccall((:roctxProfilerPause, "librocprofiler-sdk-roctx.so"),
                Cint, (UInt64,), 0) == 0
        end
    end
else
    error("expected cuda or amdgpu")
end
