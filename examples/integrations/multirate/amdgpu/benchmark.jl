using AMDGPU
include("../benchmark.jl")

AMDGPU.functional() || error("this benchmark requires a local AMDGPU device")
AMDGPU.allowscalar(false)
benchmark_threads!()
const HIP = AMDGPU.HIP

# Diagnostic only. Use the native science graph's own replay stream since
# events on the caller's default stream cannot time a captured graph.
function measure_replay!(graph, n)
    @assert graph_execution_policy(graph) isa CapturedGraphExecution
    stream = graph.context.stream
    first_event = HIP.HIPEvent(stream; do_record=false, timing=true)
    last_event = HIP.HIPEvent(stream; do_record=false, timing=true)
    submission = zeros(UInt64, n)
    completion = similar(submission)
    interval = zeros(Float64, n)
    for i in 0:n
        HIP.record(first_event)
        start = time_ns()
        ticket = step_graph_async!(graph)
        submitted = time_ns()
        try
            HIP.record(last_event)
        finally
            wait_graph_step!(ticket)
        end
        completed = time_ns()
        iszero(i) && continue
        submission[i] = submitted - start
        completion[i] = completed - start
        interval[i] = HIP.elapsed(first_event, last_event) * 1e9
    end
    report("Science graph host submission", submission)
    report("Science graph HIP stream interval", interval)
    report("Science graph host completion including event record", completion)
end

function measure_device(target, n, resolution)
    @show AMDGPU.device() target
    sim = prepare_simulation(; target, resolution)
    cpu = prepare_simulation(; resolution)
    run_until!(cpu, STOP)
    run_until!(sim, STOP)
    @assert statistics(sim) == statistics(cpu)
    @assert isapprox(sim.owner.state.applied, cpu.owner.state.applied; atol=2e-11)
    @assert isapprox(sim.owner.readout_frame, cpu.owner.readout_frame; rtol=8e-4)
    @assert isapprox(Array(science_frame(sim)), science_frame(cpu); rtol=8e-4)
    expected = Array(sim.owner.plant.science.rate)
    measure_replay!(sim.owner.plant.science.graph, n)
    @assert Array(sim.owner.plant.science.rate) == expected
    pool = AMDGPU.Mem.pool_create(AMDGPU.device())
    GC.@preserve sim begin
        GC.gc()
        AMDGPU.synchronize()
        @show AMDGPU.used_memory() AMDGPU.cached_memory()
    end
    GC.gc()
    AMDGPU.synchronize()
    @show AMDGPU.used_memory() AMDGPU.cached_memory()
    benchmark(n, target; resolution)
    @show Int(HIP.attribute(UInt64, pool, HIP.hipMemPoolAttrUsedMemHigh))
    GC.gc()
    AMDGPU.synchronize()
    @show AMDGPU.used_memory() AMDGPU.cached_memory()
end

for resolution in (8, 128, 256)
    @show resolution
    measure_device(compute_device(ROCArray(zeros(Float32, 1))), 100, resolution)
end
