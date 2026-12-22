using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, Proper, YAML, PipeWireAORTC
using AdaptiveOpticsSim.AlgorithmGraphs
using Statistics, LinearAlgebra, Serialization

const AG = AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const IC = PipeWireAORTC.InstrumentConfiguration
const backend = ARGS[1]
const directory = mkpath(ARGS[3])
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)
if backend in ("cuda", "tuned", "fused")
    using CUDA, MathDx
    CUDA.allowscalar(false)
    const target = B.compute_device(CUDA.zeros(Float32, 1))
    const execution = CapturedGraphExecution()
elseif backend == "cpu"
    const target = B.compute_device(zeros(Float32, 1))
    const execution = StreamGraphExecution()
else
    error("Expected cpu, cuda, tuned or fused")
end

# Match adaptive-optics-simulations/tools/benchmark-gpi-cuda.jl.
function cycle!(boundary)
    sequence = step_hil_frame!(boundary)
    commands = hil_command_buffer(boundary)
    phase = Float32(sequence % UInt64(1024)) * (2f0 * Float32(pi) / 1024f0)
    commands.woofer[40] = 2f-8 * sin(phase)
    commands.tweeter[900] = 3f-8 * cos(phase)
    commands.tiptilt[1] = 1f-7 * sin(phase)
    commands.tiptilt[2] = 1f-7 * cos(phase)
    adopt_hil_command!(boundary, sequence)
    return sequence
end

const WFS = AdaptiveOpticsSim.WavefrontSensors
const sides = (960, 1000, 1024)
artifact(name) = joinpath(directory, name)

function prepare(side)
    file = joinpath(ARGS[2], "gpi2/simulation/definition.yaml")
    build() = IC.prepare_system(file; target, execution, simulation_graph="production",
        settings=Dict{String,Int}())
    system = withenv("PWFS_SIDE" => string(side)) do
        backend in ("tuned", "fused") || return build()
        provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
        path = artifact("fft-$side")
        if backend == "fused"
            # Reuse every other tuned choice and force only the Pyramid layout.
            choices = provider._read_choices(path)
            key = only(filter(startswith("pyramid-"), collect(keys(choices.axes))))
            choices.axes[key] = provider.FusedMaskEndpoints
            path = artifact("control-$side")
            provider._save_choices(path, choices)
        end
        result = B.with_fft_tuning(build, B.CUDABackend(); cache_path=path)
        choices = provider._read_choices(path)
        key = only(filter(startswith("pyramid-"), collect(keys(choices.axes))))
        layout = provider._layout_name(choices.axes[key])
        backend == "fused" && @assert layout == "fused-endpoints"
        println(side, " ", layout)
        return result
    end
    p = system.graph.nodes.pyramid.owner.prepared
    @assert size(p.workspace.intensity) == (side, side)
    @assert size(p.input.opd) == size(p.output.values) == (240, 240)
    @assert WFS.pyramid_output_sampling_factor(p.front_end, 240) == 4
    @assert cycle!(system.boundary) == 1
    camera = copy(hil_frame_buffer(system.boundary))
    @assert size(camera) == (242, 240) && maximum(camera) > 0
    @assert all(iszero, view(camera, 241:242, :))
    reset_hil_boundary!(system.boundary)
    @assert cycle!(system.boundary) == 1 && camera == hil_frame_buffer(system.boundary)
    println("prepared ", backend, " ", side)
    flush(stdout)
    return system
end

function frames!(system)
    reset_hil_boundary!(system.boundary)
    opds = Matrix{Float32}[]
    rates = Matrix{Float32}[]
    for frame in 1:17
        @assert cycle!(system.boundary) == frame
        if frame in (1, 7, 17)
            push!(opds, Array(graph_output(system.graph, :pupil_opd)))
            push!(rates, Array(graph_output(system.graph, :photon_rate)))
        end
    end
    return opds, rates
end

function save_inputs(p, opds)
    mask = p.front_end.phase_mask
    @assert mask.psf_centering && mask.mask_scale == 1
    @assert mask.rooftop == mask.rotation_rad == 0
    @assert all(iszero, mask.pupil_shift_x_pixels) && all(iszero, mask.pupil_shift_y_pixels)
    @assert mask.n_pix_separation == p.front_end.pupil_samples == 60
    scale, cycles = WFS._pupil_scales(p.input, p.front_end.source, Float64)
    wavelength = 2 / cycles
    @assert wavelength ≈ Float64(7.5f-7)
    x = ((1:240) .- 120.5) ./ 240
    tilt = Float32.(repeat(x, 1, 240) .* (wavelength / 16))
    ripple = Float32.((wavelength / 32) .* sinpi.(2 .* (9 .* x .+ 5 .* x')))
    fields = (zeros(Float32, 240, 240), tilt, -tilt, ripple, -ripple, opds...)
    amplitude = Array(p.input.amplitude)
    serialize(artifact("inputs"), (; amplitude, fields, scale, wavelength))
end

# Replay only the Pyramid node on identical frozen OPDs across backends.
function optics!(system, side)
    owner = system.graph.nodes.pyramid.owner
    p = owner.prepared
    opds, rates = frames!(system)
    backend == "cpu" && side == 960 && save_inputs(p, opds)
    inputs = deserialize(artifact("inputs"))
    @assert Array(p.input.amplitude) == inputs.amplitude
    measure(opd) = begin
        copyto!(p.input.opd, opd)
        fill!(p.output.values, Float32(NaN))
        AG.enqueue_graph_node!(owner)
        rate = Array(p.output.values)
        @assert all(isfinite, rate) && minimum(rate) >= 0 && maximum(rate) > 0
        return rate
    end
    for (opd, rate) in zip(opds, rates)
        @assert isapprox(measure(opd), rate; rtol=3e-5)
    end
    serialize(artifact("$backend-$side"), map(measure, inputs.fields))
end

function sample!(system, count)
    b = system.boundary
    reset_hil_boundary!(b)
    for _ in 1:5
        cycle!(b)
    end
    times = [1e3 * (@elapsed cycle!(b)) for _ in 1:count]
    @assert !graph_failed(system.graph)
    return times
end

function main()
    systems = map(prepare, sides)
    for (system, side) in zip(systems, sides)
        optics!(system, side)
        sample!(system, 2)
    end
    GC.gc(true)
    open(artifact("$backend.csv"), "w") do io
        println(io, "backend,side,round,median_ms,p95_ms")
        for round in 1:6, index in circshift(1:3, round - 1)
            times = sample!(systems[index], backend == "cpu" ? 12 : 100)
            row = join((backend, sides[index], round, median(times), quantile(times, 0.95)), ',')
            println(io, row)
            println(row)
            flush(stdout)
        end
    end
end

main()
