# A separate CUPTI diagnostic. Preserve the unprofiled placement trials for
# latency and profile only the second trajectory of each warmed simulation.
using CUDA
include("../benchmark.jl")
include("activity.jl")
CUDA.functional() || error("a CUDA device is required")
CUDA.allowscalar(false)
benchmark_threads!()

function trace_case(folder, target, overlap, label; field_event=false)
    placement = Multirate.RatePlacement(; overlap, field_event)
    sim = prepare_simulation(; target, seed=29, resolution=128, placement)
    run_until!(sim, STOP)
    expected = Array(science_frame(sim))
    reset_simulation!(sim)
    CUDA.synchronize()
    profile_range!(folder, label) do
        run_until!(sim, STOP)
    end
    @assert Array(science_frame(sim)) == expected
    @show CUDA.device() statistics(sim)
    return expected
end

folder = only(ARGS)
ispath(folder) && error("supply an unused trace directory")
mkpath(folder)
target = compute_device(CuArray(zeros(Float32, 1)))
expected = trace_case(folder, target, false, "serial")
@assert trace_case(folder, target, true, "overlap") == expected
@assert trace_case(folder, target, true, "event"; field_event=true) == expected
