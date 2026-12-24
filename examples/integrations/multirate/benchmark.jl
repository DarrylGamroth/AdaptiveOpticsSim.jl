# Closed-loop software cost for a 10 ms synthetic trajectory, including all
# synchronous optical and RTC work. Reset and result inspection are untimed.
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using FFTW
using LinearAlgebra
include("Multirate.jl")
using .Multirate
const M = Multirate
const S = M.Simulations
const STOP = ModelTimestamp(10_000_000)

# Set budgets in the benchmark entry point, never when including these helpers.
function benchmark_threads!()
    BLAS.set_num_threads(parse(Int, get(ENV, "AOS_BLAS_THREADS", "1")))
    FFTW.set_num_threads(parse(Int, get(ENV, "AOS_FFT_THREADS", "1")))
end

# Manually enumerate the nominal experiment with the same optical owners and
# handler calls. No schedule construction, sorting, cursor or event loop.
@inline function invoke_at!(owner, name, phase, now, k)
    S.execute_event!(owner, S.SimulationEvent(ModelTimestamp(now), phase, name,
        0, UInt64(k), nothing))
end

function direct!(owner)
    for k in 1:20
        t = (k - 1) * 500_000
        invoke_at!(owner, :source_boundary, :apply, t, 2k - 1)
        invoke_at!(owner, :open_wfs, :start, t, k)
        k == 1 && invoke_at!(owner, :open_science, :start, t, 1)
        invoke_at!(owner, :sample, :start, t, 2k - 1)
        S.finish_boundary!(owner, ModelTimestamp(t), false)
        if k > 1
            invoke_at!(owner, :readout, :deliver, t + 50_000, k - 1)
            invoke_at!(owner, :measurement, :decide, t + 50_000, k - 1)
            S.finish_boundary!(owner, ModelTimestamp(t + 50_000), false)
            invoke_at!(owner, :deadline, :decide, t + 100_000, k - 1)
            S.finish_boundary!(owner, ModelTimestamp(t + 100_000), false)
            invoke_at!(owner, :release, :apply, t + 150_000, k - 1)
            S.finish_boundary!(owner, ModelTimestamp(t + 150_000), false)
            invoke_at!(owner, :effective, :apply, t + 200_000, k - 1)
            S.finish_boundary!(owner, ModelTimestamp(t + 200_000), false)
        end
        invoke_at!(owner, :source_boundary, :apply, t + 250_000, 2k)
        invoke_at!(owner, :sample, :start, t + 250_000, 2k)
        S.finish_boundary!(owner, ModelTimestamp(t + 250_000), false)
        invoke_at!(owner, :close_wfs, :finish, t + 500_000, k)
    end
    invoke_at!(owner, :close_science, :finish, 10_000_000, 1)
    invoke_at!(owner, :source_boundary, :apply, 10_000_000, 41)
    S.finish_boundary!(owner, STOP, true)
end

function check_pair(sim, direct)
    a = sim.owner
    @assert a.state.applied == direct.state.applied
    @assert a.state.updates == direct.state.updates == 19
    @assert a.state.delivered == direct.state.delivered == 19
    @assert a.state.held == direct.state.held == a.state.late == direct.state.late == 0
    @assert a.state.readout.sequence == direct.state.readout.sequence == 20
    @assert a.readout_frame == direct.readout_frame
    @assert Array(science_frame(sim)) ==
        Array(graph_output(direct.plant.camera.detector, Val(:frame)))
end

function report(label, samples)
    ordered = sort(samples)
    percentiles = map(p -> ordered[cld(p * length(samples), 100)] / 1000, (50, 95, 99, 100))
    println(label, " µs (median, p95, p99, max) ", percentiles)
end

function benchmark(repetitions, target=Backends.HostComputeDevice(); resolution=8)
    @show resolution
    # Warm both paths, including cold reconstruction and the pairing checks.
    sim = prepare_simulation(; target, resolution)
    direct = M.prepare_loop(Timing(), 17, :native, 0, target, resolution)
    run_until!(sim, STOP)
    direct!(direct)
    check_pair(sim, direct)
    reset_simulation!(sim)
    S.reset_simulation_state!(direct)
    scheduled_bytes = @allocated run_until!(sim, STOP)
    direct_bytes = @allocated direct!(direct)
    @show scheduled_bytes direct_bytes
    if target == Backends.HostComputeDevice() && FFTW.get_num_threads() == 1 &&
            BLAS.get_num_threads() == 1
        @assert scheduled_bytes == direct_bytes == 0
    end
    check_pair(sim, direct)
    @show VERSION Threads.nthreads() BLAS.get_num_threads() FFTW.get_num_threads()
    @show schedule_summary(sim) Base.summarysize(sim) Base.summarysize(direct)
    prep = @timed prepare_simulation(; target, resolution)
    baseline = @timed M.prepare_loop(Timing(), 17, :native, 0, target, resolution)
    @show prep.time prep.bytes baseline.time baseline.bytes
    scheduled_ns = zeros(UInt64, repetitions)
    direct_ns = similar(scheduled_ns)
    for i in 1:repetitions
        reset_simulation!(sim)
        S.reset_simulation_state!(direct)
        if isodd(i)
            start = time_ns()
            run_until!(sim, STOP)
            scheduled_ns[i] = time_ns() - start
            start = time_ns()
            direct!(direct)
            direct_ns[i] = time_ns() - start
        else
            start = time_ns()
            direct!(direct)
            direct_ns[i] = time_ns() - start
            start = time_ns()
            run_until!(sim, STOP)
            scheduled_ns[i] = time_ns() - start
        end
        check_pair(sim, direct)
    end
    report("Scheduled", scheduled_ns)
    report("Direct", direct_ns)
    @show repetitions Sys.maxrss()
    return scheduled_ns, direct_ns
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark_threads!()
    for resolution in (8, 128, 256)
        benchmark(resolution == 8 ? 1000 : 100; resolution)
    end
end
