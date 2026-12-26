# Report-only holdouts. Freeze the shortlist on seed 17 before observing seed 29.
include("../placement_gate.jl")
include("Placement.jl")
import .Placement as P
include("readers.jl")

# Process reservations for these fixtures, including the runtime and
# compiler. The integrated AMD device shares host memory with Julia.
const FEEDBACK_RESERVE = first(ARGS) == "amdgpu" ? 15 * 512 * 1024^2 : 4 * 1024^3
const READER_RESERVE = 224 * 1024^2
const PERIOD = 200_000
const REFRESHES = refresh_count(PERIOD)
include("calibration.jl")

function forecast_cases(folder, tag, regions, modes)
    bytes = tag.grid^2 * sizeof(Float32)
    return map((bytes - 1, bytes)) do budget
        limits = P.Budget(; device_bytes=POOL_LIMIT, host_bytes=HOST_LIMIT,
            cut_bytes=budget, total_bytes=bytes * refresh_count(tag.period))
        report = P.forecast(regions, limits)
        @assert length(modes) == length(report.rows)
        allowed = Symbol[]
        selected = modes[report.selected]
        for (mode, row) in zip(modes, report.rows)
            row.reason === :eligible && push!(allowed, mode)
            retained = mode in (:device, selected)
            record!(joinpath(folder, "forecasts.csv"), (; tag..., budget, mode, selected,
                retained, row.reason, row.median_ns, row.p95_ns, row.device, row.host,
                row.workers, row.cut, row.total, row.transfers))
        end
        predicted = Dict(zip(modes, report.rows))
        return (; budget, selected, allowed, predicted)
    end
end

struct ClockOnly end
M.Simulations.execute_event!(::ClockOnly, event) = nothing
clock_bytes(sim) = @allocated run_until!(sim, STOP)

function scheduler_check(tag)
    timing = gate_timing(tag.grid, tag.period)
    clock() = M.Simulations.prepare_simulation(ClockOnly(), M.operations(timing);
        horizon=STOP, limits=M.schedule_limits(M.Limits()))
    clock_bytes(clock())
    return clock_bytes(clock())
end

# Deduplicate across the two cut limits. Freeze and measure this set first.
# Run the full oracle separately even when every prediction was rejected.
function audit_cases(measure, folder, tag, forecasts, modes, calibration_s)
    picked = filter(m -> m === :device || any(f -> f.selected === m, forecasts), modes)
    bytes = scheduler_check(tag)
    short = @timed measure(mkpath(joinpath(folder, "shortlist")), picked)
    full = @timed measure(folder, modes)
    observed = full.value
    accepted = true
    for (; budget, selected, allowed, predicted) in forecasts
        gate = held_out_gate(allowed, predicted, observed, selected)
        retained = selected === :device ? 1 : 2
        chosen, control = short.value[selected], short.value[:device]
        confirmed = selected === :device || (chosen.median_ns <= 0.95 * control.median_ns &&
            chosen.p95_ns <= 0.95 * control.p95_ns)
        for mode in allowed
            actual, estimate = observed[mode], predicted[mode]
            median_error = abs(estimate.median_ns / actual.median_ns - 1)
            tail_error = abs(estimate.p95_ns / actual.p95_ns - 1)
            passed = gate.accepted && confirmed && median_error <= 0.10 && tail_error <= 0.15
            accepted &= passed
            record!(joinpath(folder, "checks.csv"), (; tag..., budget, mode, selected,
                retained, alternatives=length(allowed), gate..., confirmed, median_error, tail_error,
                passed, actual.median_ns, actual.p95_ns))
        end
        println((; tag..., budget, selected, gate...))
        flush(stdout)
    end
    eligible = count(m -> any(f -> m in f.allowed, forecasts), modes)
    reduction = 1 - length(picked) / eligible
    record!(joinpath(folder, "coverage.csv"), (; tag..., clock_bytes=bytes,
        retained=length(picked), eligible, reduction, calibration_s, shortlist_s=short.time,
        oracle_s=full.time, saved_s=full.time - short.time - calibration_s,
        accepted, passed=accepted && iszero(bytes) && reduction >= 0.50))
end

direct_case(f, folder) = f(folder)

function qualify_feedback(folder, tag, n)
    timing = gate_timing(tag.grid, tag.period)
    calibration = M.calibrate(timing, tag.grid)
    modes = Tuple(placement_modes(tag.path, tag.grid, tag.grid^2 * sizeof(Float32)))
    setup = @timed begin
        regions = optical_regions(folder, tag, timing, calibration, modes)
        forecast_cases(folder, tag, regions, modes)
    end
    audit_cases(folder, tag, setup.value, modes, setup.time) do destination, choices
        gate_samples(destination, tag.grid, tag.path, choices, tag.period, calibration, true, n)
    end
end

function gate_d(args; run_case=direct_case)
    length(args) in (3, 4) || error("expected backend, output, trials and optional repeat output")
    n = parse(Int, args[3])
    n >= 20 || throw(ArgumentError("need 20 samples for nearest-rank p95"))
    for folder in args[2:2:end]
        ispath(folder) && error("use a new destination")
        mkpath(folder)
        cases = ((64, PERIOD), (96, PERIOD), (128, PERIOD), (80, 175_000),
            (112, 175_000), (72, 180_000), (120, 180_000))
        for (grid, period) in cases, path in (:native, :proper)
            run_case(folder) do output
                qualify_feedback(output, (; topology=:feedback, grid, path, period), n)
            end
        end
        for topology in (:cameras, :sensors), grid in (64, 128)
            run_case(folder) do output
                qualify_readers(output, topology, grid, n)
            end
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && gate_d(ARGS)
