# Run with rocprofv3 and the matching ROCm installation. Only the marked
# interval is one steady-state trajectory. Compilation and reset precede it.
using AMDGPU
include("../benchmark.jl")
AMDGPU.functional() || error("a local AMDGPU device is required")
AMDGPU.allowscalar(false)
benchmark_threads!()

const ROCTX = "librocprofiler-sdk-roctx.so"

function trace_trajectory!(sim, label)
    run_until!(sim, STOP)
    expected = Array(science_frame(sim))
    reset_simulation!(sim)
    AMDGPU.synchronize()
    ccall((:roctxRangePushA, ROCTX), Cint, (Cstring,), label)
    try
        run_until!(sim, STOP)
    finally
        ccall((:roctxRangePop, ROCTX), Cint, ())
    end
    @assert Array(science_frame(sim)) == expected
    @show AMDGPU.device() statistics(sim)
    return expected
end

target = compute_device(ROCArray(zeros(Float32, 1)))
if "--placement" in ARGS
    # Profile each held-out trajectory after warmup, without graph timing markers.
    function trace_case(overlap, label; field_event=false)
        placement = Multirate.RatePlacement(; overlap, field_event)
        sim = prepare_simulation(; target, seed=29, resolution=128, placement)
        return trace_trajectory!(sim, label)
    end
    expected = trace_case(false, "serial")
    @assert trace_case(true, "overlap") == expected
    @assert trace_case(true, "event"; field_event=true) == expected
else
    trace_trajectory!(prepare_simulation(; target), "multirate")
end
