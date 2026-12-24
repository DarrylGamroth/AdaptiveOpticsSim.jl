# Run with rocprofv3 and the matching ROCm installation. Only the marked
# interval is one steady-state trajectory. Compilation and reset precede it.
using AMDGPU
include("../benchmark.jl")
AMDGPU.functional() || error("a local AMDGPU device is required")
AMDGPU.allowscalar(false)
benchmark_threads!()

const ROCTX = "librocprofiler-sdk-roctx.so"

function trace_trajectory!(sim)
    run_until!(sim, STOP)
    expected = Array(science_frame(sim))
    reset_simulation!(sim)
    AMDGPU.synchronize()
    ccall((:roctxRangePushA, ROCTX), Cint, (Cstring,), "multirate")
    try
        run_until!(sim, STOP)
    finally
        ccall((:roctxRangePop, ROCTX), Cint, ())
    end
    @assert Array(science_frame(sim)) == expected
    @show AMDGPU.device() statistics(sim)
end

trace_trajectory!(prepare_simulation(; target=compute_device(ROCArray(zeros(Float32, 1)))))
