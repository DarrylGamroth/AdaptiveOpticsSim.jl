# Finite placement inputs. Run each target in a fresh, exclusive process.
using AdaptiveOpticsSim.AlgorithmGraphs: ModelTimestamp
using AdaptiveOpticsSim.Backends: HostComputeDevice, compute_device
using FFTW, LinearAlgebra
include("Multirate.jl")
using .Multirate

const STOP = ModelTimestamp(10_000_000)
const TARGET = if "--amdgpu" in ARGS
    import AMDGPU
    AMDGPU.functional() || error("a functional AMDGPU device is required")
    AMDGPU.allowscalar(false)
    compute_device(AMDGPU.ROCArray(zeros(Float32, 1)))
else
    HostComputeDevice()
end

# This is the process pool high-water mark, not the size of one graph.
pool_peak(::HostComputeDevice) = nothing
function pool_peak(target)
    hip = AMDGPU.HIP
    pool = AMDGPU.Mem.pool_create(AMDGPU.device())
    return Int(hip.attribute(UInt64, pool, hip.hipMemPoolAttrUsedMemHigh))
end

# Keep dynamic selection of the plant outside the timed call.
measure_run(sim) = @timed run_until!(sim, STOP)

function trajectory(target, path)
    setup = @timed prepare_simulation(; path, target, trace_events=512, trace_frames=64)
    sim = setup.value
    run = measure_run(sim)
    peak = Sys.maxrss()
    device_peak = pool_peak(target)
    result = Multirate.resource_profile(sim)
    @assert iszero(result.schedule.dropped)
    @assert statistics(sim).updates == 19
    @assert isapprox(sum(Array(science_frame(sim))), 1_625_000; rtol=1e-5)
    @assert all(g -> g.activations == g.trace.completed && iszero(g.trace.dropped),
        result.profiles)
    return (; setup_ms=1e3 * setup.time, run_ms=1e3 * run.time, run.bytes,
        peak, device_peak, retained=Base.summarysize(sim), result)
end

function measure(target, path)
    FFTW.set_num_threads(1)
    BLAS.set_num_threads(1)
    trajectory(target, path)
    GC.gc(true)
    sample = trajectory(target, path)
    r = sample.result
    @info "10 ms profile" target path sample.setup_ms sample.run_ms sample.bytes
    @info "Storage" sample.peak sample.device_peak sample.retained r.host_copies r.host_bytes
    println("graph,policy,count,input_bytes_per_step,output_bytes_per_step,",
        "trace_bytes,submit_ns,wait_ns,device_ns")
    for (name, g) in pairs(r.profiles)
        t = g.trace
        inputs = sum(values(g.inputs); init=0)
        outputs = sum(values(g.outputs); init=0)
        submission = sum(f -> f.submitted - f.start, t.frames)
        device = all(f -> !isnothing(f.device_ns), t.frames) ?
            sum(f -> f.device_ns, t.frames) : nothing
        println(join((name, g.report.policy, g.activations, inputs, outputs, t.trace_bytes,
            submission, t.wait_ns, device), ','))
    end
    return nothing
end

abspath(PROGRAM_FILE) == (@__FILE__) && measure(TARGET, "--proper" in ARGS ? :proper : :native)
