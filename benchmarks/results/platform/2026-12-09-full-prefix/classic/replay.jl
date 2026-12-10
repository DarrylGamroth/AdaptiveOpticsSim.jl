# Offline Classic lockstep service time and matched-input science.
using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, YAML
using AdaptiveOpticsSim.AlgorithmGraphs
using LinearAlgebra, SHA, Statistics, TOML

const AG = AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const WFS = AdaptiveOpticsSim.WavefrontSensors
const IC = PipeWireAORTC.InstrumentConfiguration
const HOST = B.HostComputeDevice()

length(ARGS) == 6 || error("usage: replay.jl BACKEND CLASSIC_ROOT OUT WARMUP FRAMES_PER_TRIAL TRIALS")
const BACKEND, ROOT, OUT = ARGS[1:3]
const WARMUP, SAMPLES, TRIALS = parse.(Int, ARGS[4:6])
const SOURCE = YAML.load_file(joinpath(ROOT, "simulation/configuration.yaml"))["plant"]
const SETTINGS = SOURCE["settings"]
const DEFINITION = joinpath(ROOT, SOURCE["definition"])

if BACKEND == "cuda"
    using CUDA
    CUDA.allowscalar(false)
    const TARGET = B.compute_device(CUDA.zeros(Float32, 1))
    device_allocations() = CUDA.CUDACore.alloc_stats
    runtime_details() = (; package=string(pkgversion(CUDA)), device=CUDA.name(CUDA.device()),
        driver=string(CUDA.driver_version()), runtime=string(CUDA.runtime_version()))
elseif BACKEND == "amdgpu"
    using AMDGPU
    AMDGPU.allowscalar(false)
    const TARGET = B.compute_device(AMDGPU.zeros(Float32, 1))
    device_allocations() = AMDGPU.alloc_stats
    runtime_details() = (; package=string(pkgversion(AMDGPU)), device=string(AMDGPU.device()),
        runtime=string(AMDGPU.HIP.runtime_version()))
elseif BACKEND == "cpu"
    const TARGET = HOST
    device_allocations() = nothing
    runtime_details() = (; device=Sys.CPU_NAME)
else
    error("choose cpu, amdgpu, or cuda")
end

host_execution(target) = target === HOST ? StreamGraphExecution() : CapturedGraphExecution()

function system(graph_name, target)
    return IC.prepare_system(DEFINITION;
        settings=SETTINGS, simulation_graph=graph_name, calibration=graph_name == "calibration",
        target, execution=host_execution(target))
end

# Frame 1 uses the declared zero command. Every subsequent frame uses the
# 10 nm command accepted in response to the preceding frame.
function write_command!(values, sequence)
    values[1] = isodd(sequence) ? 1f-8 : -1f-8
    return nothing
end

function replay_frame!(plant, sequence)
    stamp = step_hil_frame_at!(plant.boundary, plant.driver)
    stamp.sequence == sequence || error("unexpected Classic frame sequence")
    write_command!(hil_command_buffer(plant.boundary), sequence)
    adopt_hil_command!(plant.boundary, stamp.sequence)
    return nothing
end

function replay_block!(plant, first, count)
    for sequence in first:(first + count - 1)
        replay_frame!(plant, sequence)
    end
    return nothing
end

function time_block!(plant, first, times)
    for index in eachindex(times)
        started = time_ns()
        replay_frame!(plant, first + index - 1)
        times[index] = time_ns() - started
    end
    return nothing
end

function measure_allocations!(plant, first, count)
    device = device_allocations()
    device_before = device === nothing ? nothing : copy(device)
    before = Base.gc_num()
    replay_block!(plant, first, count)
    difference = Base.GC_Diff(Base.gc_num(), before)
    result = Dict("frames" => count, "julia_bytes" => difference.allocd,
        "julia_allocations" => Base.gc_alloc_count(difference),
        "julia_gc_pauses" => difference.pause)
    if device !== nothing
        delta = copy(device) - device_before
        result["device_bytes"] = delta.alloc_bytes
        result["device_allocations"] = delta.alloc_count
    end
    return result
end

function measure!(plant)
    # Warm the timing/clock path too. The graph already completes before the
    # boundary copies the frame, and command adoption waits for its target copy.
    time_block!(plant, 1, Vector{UInt64}(undef, WARMUP))
    sequence = WARMUP + 1
    times = Matrix{UInt64}(undef, SAMPLES, TRIALS)
    summaries = map(axes(times, 2)) do trial
        samples = view(times, :, trial)
        time_block!(plant, sequence + (trial - 1) * SAMPLES, samples)
        report = Dict("trial" => trial, "frames" => SAMPLES,
            "p50_ms" => median(samples) / 1e6, "p90_ms" => quantile(samples, 0.9) / 1e6,
            "max_ms" => maximum(samples) / 1e6)
        println(report)
        flush(stdout)
        return report
    end
    open(joinpath(OUT, "samples.csv"), "w") do io
        println(io, "trial,sequence,service_ns")
        for trial in axes(times, 2), index in axes(times, 1)
            println(io, trial, ',', sequence + (trial - 1) * SAMPLES + index - 1, ',', times[index, trial])
        end
    end
    sequence += SAMPLES * TRIALS
    measure_allocations!(plant, sequence, 2)
    allocation = measure_allocations!(plant, sequence + 2, SAMPLES)
    report = Dict{String,Any}("trials" => summaries, "allocations" => allocation,
        "pooled_p50_ms" => median(vec(times)) / 1e6)
    if length(times) >= 100
        report["pooled_p95_ms"] = quantile(vec(times), 0.95) / 1e6
    end
    if length(times) >= 1000
        report["pooled_p99_ms"] = quantile(vec(times), 0.99) / 1e6
    end
    return report
end

function relative_l2(actual, reference)
    size(actual) == size(reference) || error("Optical product shape mismatch")
    numerator, denominator = 0.0, 0.0
    for (a, b) in zip(actual, reference)
        isfinite(a) && isfinite(b) || error("Nonfinite optical sample")
        numerator += abs2(a - b)
        denominator += abs2(b)
    end
    return sqrt(numerator / max(denominator, eps(Float64)))
end

function compare_flux(actual, reference)
    flux = sum(Float64, actual)
    reference_flux = sum(Float64, reference)
    isfinite(flux) && reference_flux > 0 || error("Invalid photon flux")
    return abs(flux - reference_flux) / reference_flux
end

function optical_field(graph)
    optics = AG.prepared_graph_node(graph, Val(:shwfs)).prepared.optics
    return Array(WFS.microlens_propagation_workspace(optics.propagation).fft_stack)
end

function matched_frame!(oracle, sequence, atmospheric_opd, command)
    AG.copyto_graph_input!(oracle.graph, :uncompensated_opd, atmospheric_opd)
    stamp = step_hil_frame_at!(oracle.boundary, oracle.driver)
    stamp.sequence == sequence || error("unexpected Classic calibration frame sequence")
    copyto!(hil_command_buffer(oracle.boundary), command)
    adopt_hil_command!(oracle.boundary, stamp.sequence)
    return nothing
end

# Share only the initial random screens. The CPU advances wind and renders
# each layer independently of the captured graph and its replay workspace.
function atmosphere_oracle(plant)
    node = only(filter(node -> AG._node_name(node) === :atmosphere, plant.definition.nodes))
    target = AG.prepared_graph_node(plant.graph, Val(:atmosphere))
    atmosphere_opd = zeros(Float32, size(target.pupil.opd))
    cpu = AG.prepare_graph_node(AG._node_type(node), node.config, node.props,
        (;), (; atmosphere_opd), (;), HOST)
    screens = AdaptiveOpticsSim.Atmospheres._moving_layer_screens
    for (dest, src) in zip(cpu.atmosphere.layers, target.atmosphere.layers)
        for (a, b) in zip(screens(dest), screens(src))
            copyto!(a.state.phase_rad, Array(b.state.phase_rad))
        end
    end
    return cpu
end

function detector_oracle(plant, input)
    node = only(filter(node -> AG._node_name(node) === :detector, plant.definition.nodes))
    config = node.config
    source = zeros(eltype(input), size(input))
    frame = zeros(Float32, size(hil_frame_buffer(plant.boundary)))
    detector = AG.prepare_graph_node(AG._node_type(node), config, node.props,
        (; photon_rate=source), (; frame), (;), HOST)
    return (; detector, config, source, frame)
end

mutable struct Moments
    count::Int
    total::Float64
    squared_total::Float64
    zeros::Int
end

Moments() = Moments(0, 0.0, 0.0, 0)

function observe!(bucket, sample, baseline)
    residual = sample - baseline
    bucket.count += 1
    bucket.total += residual
    bucket.squared_total += abs2(residual)
    bucket.zeros += iszero(sample)
    return nothing
end

function moments(bucket)
    bucket.count > 0 || error("empty detector statistics bucket")
    mean = bucket.total / bucket.count
    return Dict("pixels" => bucket.count, "mean_residual_adu" => mean,
        "variance_adu2" => bucket.squared_total / bucket.count - abs2(mean),
        "zero_fraction" => bucket.zeros / bucket.count)
end

function compare_noise!(target, reference, target_frame, oracle, photon_rate)
    copyto!(oracle.source, photon_rate)
    AG.step_graph_node!(oracle.detector)
    config = oracle.config
    adc_max = 2^config.bits - 1
    for (actual, cpu, rate) in zip(target_frame, oracle.frame, photon_rate)
        0 <= actual <= adc_max && isinteger(actual) || error("Classic frame sample violates ADC range")
        signal = rate * config.exposure_duration_s * config.quantum_efficiency
        expected = clamp(signal * config.gain * adc_max / config.full_well_e, 0, adc_max)
        kind = signal <= 1e-4 ? :dark : :illuminated
        observe!(target[kind], actual, expected)
        observe!(reference[kind], cpu, expected)
    end
end

function check_noise(target, reference)
    report = Dict{String,Any}()
    for kind in (:dark, :illuminated)
        a, b = moments(target[kind]), moments(reference[kind])
        # This is a gross cross-RNG check on pooled conditional moments.
        # Dark/illuminated grouping keeps clipping at zero visible.
        abs(a["mean_residual_adu"] - b["mean_residual_adu"]) <= 0.10 ||
            error("Classic $kind detector residual mean differs. Target $a, CPU $b")
        abs(a["variance_adu2"] - b["variance_adu2"]) <= max(0.05, 0.08 * b["variance_adu2"]) ||
            error("Classic $kind detector residual variance differs. Target $a, CPU $b")
        abs(a["zero_fraction"] - b["zero_fraction"]) <= 0.03 ||
            error("Classic $kind detector zero fraction differs. Target $a, CPU $b")
        report[string(kind)] = Dict("target" => a, "cpu" => b)
    end
    return report
end

function validate!(target_system, sample_count)
    reset_hil_boundary!(target_system.boundary, target_system.driver)
    cpu_atmosphere = atmosphere_oracle(target_system)
    oracle = system("calibration", HOST)
    noiseless = TARGET === HOST ? oracle : system("calibration", TARGET)
    expected = detector_oracle(target_system, Array(graph_output(target_system.graph, :shwfs_photon_rate)))
    noise_target = (dark=Moments(), illuminated=Moments())
    noise_reference = (dark=Moments(), illuminated=Moments())
    rows = Dict{String,Any}[]
    previous_atmosphere = nothing
    for sequence in 1:sample_count
        replay_frame!(target_system, sequence)
        graph = target_system.graph
        atmosphere = Array(graph_output(graph, :atmosphere_opd))
        AG.step_graph_node!(cpu_atmosphere)
        atmosphere_error = relative_l2(atmosphere, cpu_atmosphere.pupil.opd)
        atmosphere_error <= 5e-5 || error("Classic atmosphere mismatch at frame $sequence: $atmosphere_error")
        next_command = copy(hil_command_buffer(target_system.boundary))
        matched_frame!(oracle, sequence, atmosphere, next_command)
        noiseless === oracle || matched_frame!(noiseless, sequence, atmosphere, next_command)
        rate = Array(graph_output(graph, :shwfs_photon_rate))
        cpu_rate = graph_output(oracle.graph, :shwfs_photon_rate)
        pupil = Array(graph_output(graph, :pupil_opd))
        cpu_pupil = graph_output(oracle.graph, :pupil_opd)
        dm = Array(graph_output(graph, :pdm_surface_opd))
        cpu_dm = graph_output(oracle.graph, :pdm_surface_opd)
        field = optical_field(graph)
        cpu_field = optical_field(oracle.graph)
        camera = hil_frame_buffer(noiseless.boundary)
        cpu_camera = hil_frame_buffer(oracle.boundary)
        noisy = hil_frame_buffer(target_system.boundary)
        atmosphere_change = previous_atmosphere === nothing ? 0.0 : relative_l2(atmosphere, previous_atmosphere)
        (sequence == 1 || atmosphere_change > 0.0) || error("Classic atmosphere did not advance")
        previous_atmosphere = atmosphere
        row = Dict("sequence" => sequence, "atmosphere_opd_rel_l2" => atmosphere_error,
            "pupil_opd_rel_l2" => relative_l2(pupil, cpu_pupil),
            "dm_opd_rel_l2" => relative_l2(dm, cpu_dm), "lenslet_field_rel_l2" => relative_l2(field, cpu_field),
            "photon_rate_rel_l2" => relative_l2(rate, cpu_rate), "photon_flux_rel_error" => compare_flux(rate, cpu_rate),
            "photon_flux_per_s" => sum(Float64, rate), "atmosphere_rms_m" => norm(atmosphere) / sqrt(length(atmosphere)),
            "atmosphere_change_rel_l2" => atmosphere_change,
            "noiseless_frame_max_adu" => maximum(abs(Float64(a) - Float64(b)) for (a, b) in zip(camera, cpu_camera)),
            "noiseless_frame_different_pixels" => count(pair -> !isequal(pair...), zip(camera, cpu_camera)))
        for metric in ("pupil_opd_rel_l2", "dm_opd_rel_l2", "lenslet_field_rel_l2", "photon_rate_rel_l2")
            row[metric] <= 5e-5 || error("Classic parity failed at frame $sequence for $metric: $(row[metric])")
        end
        row["photon_flux_rel_error"] <= 1e-5 || error("Classic photon flux parity failed at frame $sequence: $row")
        row["noiseless_frame_max_adu"] <= 1 && row["noiseless_frame_different_pixels"] <= 32 ||
            error("Classic noiseless detector parity failed at frame $sequence: $row")
        norm(cpu_field) > 0 || error("Expected nonzero lenslet field")
        size(noisy) == (352, 352) || error("Classic detector shape changed")
        compare_noise!(noise_target, noise_reference, noisy, expected, rate)
        push!(rows, row)
    end
    peak_metrics = (
        "atmosphere_opd_rel_l2", "pupil_opd_rel_l2", "dm_opd_rel_l2", "lenslet_field_rel_l2", "photon_rate_rel_l2",
        "photon_flux_rel_error", "noiseless_frame_max_adu", "noiseless_frame_different_pixels",
    )
    peaks = Dict(metric => maximum(row[metric] for row in rows) for metric in peak_metrics)
    return Dict("frames" => rows, "peaks" => peaks,
        "lenslet_field_shape" => collect(size(optical_field(oracle.graph))),
        "stochastic_detector" => check_noise(noise_target, noise_reference))
end

function provenance(plant)
    paths = ["instrument.yaml", "simulation/configuration.yaml", "simulation/definition.yaml",
        "simulation/production.yaml", "simulation/calibration.yaml", "../mirrors/alpao/hsdm277.yaml"]
    sources = Dict(path => bytes2hex(open(sha256, joinpath(ROOT, path))) for path in paths)
    manifests = [joinpath(dirname(project), "Manifest.toml") for project in Base.load_path()]
    return Dict("backend" => BACKEND, "source_revision" => readchomp(`git -C $ROOT rev-parse HEAD`),
        "aos_revision" => readchomp(`git -C $(pkgdir(AdaptiveOpticsSim)) rev-parse HEAD`),
        "driver_sha256" => bytes2hex(open(sha256, @__FILE__)),
        "manifest_sha256" => Dict(basename(dirname(path)) => bytes2hex(open(sha256, path))
            for path in manifests if isfile(path)),
        "source_sha256" => sources,
        "prescription_identity" => IC.prescription_identity(plant.declaration, plant.configured),
        "julia" => string(VERSION), "opt_level" => Int(Base.JLOptions().opt_level),
        "threads" => Threads.nthreads(), "kernel" => readchomp(`uname -sr`),
        "cpu" => Sys.CPU_NAME, "affinity" => readchomp(`taskset -pc $(getpid())`),
        "blas_threads" => BLAS.get_num_threads(), "aos" => string(pkgversion(AdaptiveOpticsSim)),
        "hil" => string(pkgversion(AdaptiveOpticsSimPipeWireHIL)), "rtc" => string(pkgversion(PipeWireAORTC)),
        "runtime" => Dict(string(k) => v for (k, v) in pairs(runtime_details())),
        "warmup_frames" => WARMUP, "atmosphere_seed" => plant.settings.atmosphere.rng_seed,
        "detector_seed" => only(node.config.rng_seed for node in plant.definition.nodes
            if AG._node_name(node) === :detector),
        "period_ns" => round(Int, Float64(plant.frame_period_s) * 1e9),
        "command_count" => length(hil_command_buffer(plant.boundary)),
        "camera_shape" => collect(size(hil_frame_buffer(plant.boundary))),
        "pupil_shape" => collect(size(graph_output(plant.graph, :pupil_opd))),
        "captured_nodes" => captured_graph_node_count(plant.graph),
        "graph_nodes" => [String(AG._node_name(node)) for node in plant.definition.nodes])
end

function main()
    all(>(0), (WARMUP, SAMPLES, TRIALS)) || error("frame and trial counts must be positive")
    Threads.nthreads() == 1 || error("run Classic with one Julia thread")
    mkpath(OUT)
    isfile(joinpath(OUT, "samples.csv")) && error("choose a fresh result path")
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    println("Preparing ", BACKEND, " Classic ", SETTINGS)
    flush(stdout)
    plant = system("production", TARGET)
    report = provenance(plant)
    report["graph_nodes"] == ["atmosphere", "pdm", "pupil_opd_composition", "shwfs", "detector"] ||
        error("Classic production graph changed")
    report["captured_nodes"] == (TARGET === HOST ? 0 : 5) ||
        error("Unexpected Classic native graph capture")
    println("Prepared ", report["graph_nodes"], ", target captured nodes = ", report["captured_nodes"])
    flush(stdout)
    report["timing"] = measure!(plant)
    open(io -> TOML.print(io, report; sorted=true), joinpath(OUT, "result.toml"), "w")
    println("Validating matched optical products and stochastic camera")
    flush(stdout)
    report["science"] = validate!(plant, 12)
    open(io -> TOML.print(io, report; sorted=true), joinpath(OUT, "result.toml"), "w")
    println("Classic replay passed")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
