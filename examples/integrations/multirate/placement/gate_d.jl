# Report-only holdout. Forecast from frozen phase 6.4 records and isolated
# probes before measuring any combined topology. Never execute from the report.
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
const TRAINING = normpath(joinpath(@__DIR__, "../../../../benchmarks/results/platform",
    "2026-12-25-cuda-placement"))

function training_samples(backend)
    sets = backend == "cuda" ? ("gate", "repeat") : ("amdgpu",)
    data = Dict{Tuple{Int,Symbol,Int,Symbol},Vector{Tuple{Int,Int}}}()
    for run in sets
        for line in Iterators.drop(eachline(joinpath(TRAINING, run, "samples.csv")), 1)
            row = split(line, ',')
            length(row) == 13 || error("unexpected sample schema")
            row[5] == "17" && row[7] != "0" || continue
            period = parse(Int, row[3])
            @assert period in (125_000, 250_000)
            key = (parse(Int, row[1]), Symbol(row[2]), period, Symbol(row[6]))
            push!(get!(data, key, Tuple{Int,Int}[]), (parse(Int, row[9]), parse(Int, row[12])))
        end
    end
    return Dict(key => begin
        length(values) >= 20 || error("insufficient training history")
        (; quantiles(first.(values))..., peak=maximum(last, values))
    end for (key, values) in data)
end

function predict_region(data, grid, path, mode)
    64 <= grid <= 128 || throw(ArgumentError("outside the measured grid range"))
    function at(size)
        sample(t) = (; data[size, path, t, mode]..., count=refresh_count(t))
        return predict_placement(sample(250_000), sample(125_000), REFRESHES)
    end
    grid == 64 && return at(64)
    grid == 128 && return at(128)
    return predict_placement((; at(64)..., count=64^2), (; at(128)..., count=128^2), grid^2)
end

function optical_regions(data, grid, path)
    bytes = grid^2 * sizeof(Float32)
    options = map(Tuple(placement_modes(path, grid, bytes))) do mode
        estimate = predict_region(data, grid, path, mode)
        host = mode in (:host_science, :host_overlap)
        # These costs cover the entire measured region, including joins,
        # copies, and callbacks to the host controller.
        P.Option(; name=mode, target=:device, estimate.median_ns, estimate.p95_ns,
            device_bytes=estimate.peak, host_bytes=FEEDBACK_RESERVE,
            internal_bytes=host ? bytes : 0, transfers=host ? REFRESHES : 0)
    end
    return (P.Region(; id=:feedback, pinned=:device,
        writes=(:atmosphere, :mirror, :controller, :wfs, :science), options),)
end

function forecast_cases(folder, tag, regions, modes)
    bytes = tag.grid^2 * sizeof(Float32)
    return map((bytes - 1, bytes)) do budget
        limits = P.Budget(; device_bytes=POOL_LIMIT, host_bytes=HOST_LIMIT,
            cut_bytes=budget, total_bytes=bytes * REFRESHES)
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

function scheduler_check(grid)
    timing = Timing(; source=PeriodicSchedule(; period_ns=PERIOD),
        science=PeriodicSchedule(; period_ns=grid == 64 ? 5_000_000 : 10_000_000))
    clock() = M.Simulations.prepare_simulation(ClockOnly(), M.operations(timing);
        horizon=STOP, limits=M.schedule_limits(M.Limits()))
    clock_bytes(clock())
    return clock_bytes(clock())
end

# Deduplicate across the two cut limits. Freeze and measure this set first.
# Run the full oracle separately even when every prediction was rejected.
function audit_cases(measure, folder, tag, forecasts, modes)
    picked = filter(m -> m === :device || any(f -> f.selected === m, forecasts), modes)
    bytes = scheduler_check(tag.grid)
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
        retained=length(picked), eligible, reduction, shortlist_s=short.time, oracle_s=full.time,
        accepted, passed=accepted && iszero(bytes) && reduction >= 0.50))
end

direct_case(f, folder) = f(folder)

function gate_d(args; run_case=direct_case)
    backend, folder, trials = args
    n = parse(Int, trials)
    n >= 20 || throw(ArgumentError("need 20 samples for nearest-rank p95"))
    ispath(folder) && error("use a new destination")
    mkpath(folder)
    data = training_samples(backend)
    for grid in (64, 96, 128), path in (:native, :proper)
        tag = (; topology=:feedback, grid, path, period=PERIOD)
        regions = optical_regions(data, grid, path)
        modes = map(o -> o.name, only(regions).options)
        calibration = M.calibrate(Timing(), grid)
        run_case(folder) do output
            forecasts = forecast_cases(output, tag, regions, modes)
            audit_cases(output, tag, forecasts, modes) do destination, choices
                gate_samples(destination, grid, path, choices, PERIOD, calibration, true, n)
            end
        end
    end
    for topology in (:cameras, :sensors), grid in (64, 128)
        run_case(folder) do output
            qualify_readers(output, data, topology, grid, n)
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && gate_d(ARGS)
