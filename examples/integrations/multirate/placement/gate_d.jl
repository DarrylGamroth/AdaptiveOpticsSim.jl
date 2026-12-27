# Report-only holdouts. Freeze the shortlist on seed 17 before observing seed 29.
include("../placement_gate.jl")
include("../decision_cache.jl")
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

function forecast_cases(folder, tag, regions, modes, stable)
    bytes = tag.grid^2 * sizeof(Float32)
    return map((bytes - 1, bytes)) do budget
        limits = P.Budget(; device_bytes=POOL_LIMIT, host_bytes=HOST_LIMIT,
            cut_bytes=budget, total_bytes=bytes * refresh_count(tag.period))
        report = P.forecast(regions, limits)
        @assert length(modes) == length(report.rows)
        allowed = Symbol[]
        selected = stable ? modes[report.selected] : :device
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

function audit_cases(folder, tag, forecasts, modes, picked, bytes, setup, short, full)
    stable = setup.value.result.stable && setup.value.result.usable
    observed = full.value
    accepted = stable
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
            passed = stable && gate.accepted && confirmed && median_error <= 0.10 && tail_error <= 0.15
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
        retained=length(picked), eligible, reduction, calibration_s=setup.time, shortlist_s=short.time,
        oracle_s=full.time, saved_s=full.time - short.time - setup.time,
        accepted, passed=accepted && iszero(bytes) && reduction >= 0.50))
end

direct_case(f, folder) = f(folder)

# Reuse is optional and local to one trusted writer. Only CUDA has a
# complete device identity here. Cache hits always requalify the shortlist.
function cache_context(backend, directory, n)
    isempty(directory) && return nothing
    backend == "cuda" || throw(ArgumentError("persistent probes require CUDA identity"))
    root = normpath(joinpath(@__DIR__, "../../../.."))
    project = Base.active_project()
    files = [project, joinpath(dirname(project), "Manifest.toml"),
        joinpath(@__DIR__, "..", "pyramid.conf")]
    preferences = joinpath(dirname(project), "LocalPreferences.toml")
    isfile(preferences) && push!(files, preferences)
    for dir in (@__DIR__, dirname(@__DIR__), joinpath(@__DIR__, "compiled", "src"))
        isdir(dir) || continue
        append!(files, filter(f -> endswith(f, ".jl"), readdir(dir; join=true)))
    end
    options = Base.JLOptions()
    identity = decision_key(:placement_v1, source_key(root, files), device_identity(),
        Float32, n, POOL_LIMIT, HOST_LIMIT, options.opt_level, options.check_bounds,
        options.fast_math, bytes2hex(open(sha256, unsafe_string(options.image_file))),
        get(ENV, "AOS_PLACEMENT_WORKLOAD", "0"))
    return (; directory=mkpath(directory), identity)
end

function plan_case(folder, tag, timing, calibration, modes, n, cache)
    names = tag.topology === :feedback ? modes : READER_COSTS
    key = isnothing(cache) ? "disabled" : decision_key(cache.identity, tag, timing, names)
    path = isnothing(cache) ? "" : joinpath(cache.directory, key * ".costs")
    regular_destination(path) || (path = "")
    costs = isempty(path) ? nothing : load_profile(path, key, names, POOL_LIMIT)
    status = isempty(path) ? :disabled : isnothing(costs) ? :miss : :hit
    result = check_profile!(path) do
        if tag.topology === :feedback
            optical_regions(folder, tag, timing, calibration, modes, costs)
        else
            reader_regions(folder, tag, timing, calibration, n, costs)
        end
    end
    for (name, cost) in zip(names, result.costs)
        record!(joinpath(folder, "costs.csv"), (; tag..., key, status, name,
            cost.median_ns, cost.p95_ns, cost.mad_ns, cost.peak))
    end
    forecasts = forecast_cases(folder, tag, result.regions, modes, result.stable && result.usable)
    if tag.topology !== :feedback
        for (mode, binding) in zip(modes, BINDINGS)
            @assert Base.tail(first(forecasts).predicted[mode].choices) == binding
        end
    end
    return (; path, key, names, status, forecasts, result)
end

const READER_MODES = (:device, :host_fast, :host_slow, :host_both)
const BINDINGS = ((:device, :device), (:host, :device), (:device, :host), (:host, :host))

function measure_modes(folder, tag, timing, calibration, modes, n)
    if tag.topology === :feedback
        return gate_samples(folder, tag.grid, tag.path, modes, tag.period, calibration, true, n)
    end
    bindings = map(m -> BINDINGS[findfirst(==(m), READER_MODES)], modes)
    return reader_audit(folder, tag, timing, calibration, modes, bindings, n)
end

function qualification(folder, tag, timing, calibration, modes, n, ::Val{:oracle}, cache)
    full = @timed measure_modes(folder, tag, timing, calibration, modes, n)
    record!(joinpath(folder, "oracle.csv"), (; tag..., eligible=length(modes),
        oracle_s=full.time, compile_s=full.compile_time))
    return nothing
end

function qualification(folder, tag, timing, calibration, modes, n, role, cache)
    setup = @timed plan_case(folder, tag, timing, calibration, modes, n, cache)
    (; forecasts, result, status, key, path, names) = setup.value
    picked = filter(m -> m === :device || any(f -> f.selected === m, forecasts), modes)
    bytes = scheduler_check(tag)
    eligible = count(m -> any(f -> m in f.allowed, forecasts), modes)
    short = @timed check_profile!(path) do
        measure_modes(mkpath(joinpath(folder, "shortlist")), tag, timing, calibration, picked, n)
    end
    control = short.value[:device]
    confirmed = all(picked) do mode
        actual = short.value[mode]
        mode === :device || (actual.median_ns <= 0.95 * control.median_ns &&
            actual.p95_ns <= 0.95 * control.p95_ns)
    end
    record!(joinpath(folder, "selection.csv"), (; tag..., status, key, result.stable,
        result.warm, result.usable, confirmed, clock_bytes=bytes, retained=length(picked),
        eligible, calibration_s=setup.time, compile_s=setup.compile_time,
        shortlist_s=short.time, shortlist_compile_s=short.compile_time))
    if role === Val(:both)
        full = @timed measure_modes(folder, tag, timing, calibration, modes, n)
        audit_cases(folder, tag, forecasts, modes, picked, bytes, setup, short, full)
    end
    # Publication depends on the measured shortlist alone, never the oracle.
    isempty(path) && return nothing
    return (; path, key, names, result.costs, publish=result.stable && result.usable &&
        confirmed && iszero(bytes) && 2 * length(picked) <= eligible)
end

function run_matrix(folder, n, role, cache, run_case, rotation)
    grids = ((64, PERIOD), (96, PERIOD), (128, PERIOD), (80, 175_000),
        (112, 175_000), (72, 180_000), (120, 180_000), (88, 160_000), (104, 160_000))
    cases = [(; topology=:feedback, grid, path, period) for (grid, period) in grids
        for path in (:native, :proper)]
    for topology in (:cameras, :sensors), grid in (64, 128)
        push!(cases, (; topology, grid, path=:native, period=PERIOD))
    end
    for tag in circshift(cases, rotation)
        pending = run_case(folder) do output
            timing = gate_timing(tag.grid, tag.period)
            calibration = M.calibrate(timing, tag.grid)
            modes = tag.topology === :feedback ?
                Tuple(placement_modes(tag.path, tag.grid, tag.grid^2 * sizeof(Float32))) :
                READER_MODES
            qualification(output, tag, timing, calibration, modes, n, role, cache)
        end
        if !isnothing(pending)
            if pending.publish
                save_profile(pending.path, pending.key, pending.names, pending.costs, POOL_LIMIT)
            else
                invalidate_decision(pending.path)
            end
        end
        println((; tag..., destination=basename(folder)))
        flush(stdout)
    end
end

function gate_d(args; run_case=direct_case)
    length(args) in (3, 4) || error("expected backend, output, trials and optional repeat output")
    n = parse(Int, args[3])
    n >= 20 || throw(ArgumentError("need 20 samples for nearest-rank p95"))
    mode = Symbol(get(ENV, "AOS_GATE_RUN", "both"))
    mode in (:plan, :oracle, :both) || throw(ArgumentError("unknown run"))
    rotation = parse(Int, get(ENV, "AOS_GATE_ROTATION", "0"))
    for folder in args[2:2:end]
        ispath(folder) && error("use a new destination")
        mkpath(folder)
        elapsed = @timed begin
            cache = mode === :oracle ? nothing :
                cache_context(first(args), get(ENV, "AOS_GATE_CACHE", ""), n)
            run_matrix(folder, n, Val(mode), cache, run_case, rotation)
        end
        record!(joinpath(folder, "matrix.csv"), (; mode, n, rotation, elapsed.time,
            elapsed.compile_time, elapsed.gctime, elapsed.bytes, host_peak=Sys.maxrss()))
        @assert Sys.maxrss() <= HOST_LIMIT
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && gate_d(ARGS)
