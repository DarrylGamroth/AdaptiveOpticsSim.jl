# Run the same clocked source and both detector graphs used by the simulation.
# No transport or RTC. Usage: clocked_exposures.jl cuda SIMULATIONS [trace]
include("../../../test/spiders_external_pupil.jl")
using Test, Statistics
import AdaptiveOpticsSimPipeWireHIL
const EP = AdaptiveOpticsSimPipeWireHIL.ExternalPupil

function clocked_plant(directory, target, samples, sample_at)
    config = YAML.load_file(joinpath(directory, "generated/fitted-no-ghosts/simulation.yaml"))
    selection = config["plant"]
    definition = joinpath(directory, selection["definition"])
    settings = selection["settings"]
    phase = selection["chopping"]["scc"]
    chopping = (scc=(unfringed_graph=phase["unfringed_graph"],
        initial_phase=Symbol(phase["initial_phase"])),)
    plant = IC.prepare_external_pupil(definition; settings, target, chopping)
    exposure = only(unique(e.duration_ns for e in values(plant.exposures)))
    period_ns, remainder = divrem(exposure, samples)
    @assert period_ns > 0 && iszero(remainder)
    declaration = IC.load_simulation(definition)
    configured = IC.settings(declaration, settings)
    document = IC.graph_document(declaration, configured; simulation_graph=config["source_graph"])
    screen = only(n for n in document["nodes"] if n["type"] == "spatial_ao_residual_f32")
    screen["config"]["atmosphere_step"] = period_ns / 1e9
    screen["config"]["sample_at"] = String(sample_at)
    source = IC.prepare_system((; declaration, configured, document);
        target=CPU, execution=StreamGraphExecution())
    amplitude = IC.binding_values(declaration, configured,
        declaration.document["bindings"][config["source_amplitude_binding"]])
    pupil = (; shape=(2, size(amplitude)...))
    science = EP.prepare_clocked_source((; plant, pupil); source, amplitude,
        command_input=Symbol(config["command_input"]), period_ns,
        pupil_axes=Tuple(config["source_pupil_axes"]))
    if target != CPU
        for graph in (values(branch_graphs(plant))...,
                (o.response.graph for o in values(plant.observations))...)
            @test captured_graph_node_count(graph) == length(graph.nodes) > 0
        end
    end
    return (; science, samples, exposure, sample_at)
end

function reset_run!(run)
    EP.reset_clocked_source!(run.science)
    reset_external_pupil!(run.science.plant)
end

# Use exactly the same captures and scientific state for the control. Only
# the parent graphs are omitted. Always run the two views serially.
function separate_submissions(run)
    p = run.science.plant
    @assert p.propagation === nothing && p.frames !== nothing
    plant = PreparedExternalPupil(p.graphs, p.exposures, p.pupil_opd, p.pupil_amplitude,
        p.observations, p.input_names, p.propagation, p.exposure_execution,
        p.sampling_nodes, p.readonly_sampling, nothing, p.state)
    return merge(run, (; science=merge(run.science, (; plant))))
end

function probe_commands(science)
    return map((0f0, 0.01f0, -0.015f0)) do value
        command = zero(science.source_command)
        command[100] = value
        command[200] = -2value
        command
    end
end

function check_pair!(run, commands, reference=nothing)
    reset_run!(run)
    (; science, samples, exposure) = run
    period = science.source_period_ns
    frames = Matrix{Float32}[]
    pupils = Matrix{Float32}[]
    mirrors = Matrix{Float32}[]
    tick = 0
    function emit(name, image, metadata)
        frame = length(frames) ÷ 2
        @test tick == (frame + 1) * samples
        @test metadata.pts == frame * exposure
        @test metadata.duration == exposure && metadata.sequence == frame + 1
        @test name == (iseven(length(frames)) ? :llowfs : :scc)
        if name == :scc
            @test metadata.chopped_image_kind == (frame == 0 ? :fringed : :unfringed)
        end
        push!(frames, Array(image))
    end
    # Commands change at 4 ms inside F and at 10 ms on the F/U boundary.
    # The sampling point changes where the sky is evaluated, never which
    # command is in force at the opening of the sample interval.
    @test exposure == 10_000_000
    for i in 1:2samples
        tick = i
        start = (i - 1) * period
        command = commands[start < 4_000_000 ? 1 : start < exposure ? 2 : 3]
        @test model_nanoseconds(next_model_timestamp(science.source_driver)) == start
        @test EP.step_clocked_source!(emit, science, command; generation=UInt64(1)) == i
        @test length(frames) == 2 * (i ÷ samples)
        push!(pupils, copy(science.source_pupil_opd))
        push!(mirrors, copy(science.source_dm_opd))
        for branch in branch_graphs(science.plant)
            @test Array(graph_input(branch, :dm_opd)) == mirrors[end]
        end
        if reference !== nothing
            # For [0,2), [2,4), … use the 1, 3, … ms endpoint states.
            j = 2i - 1
            @test pupils[end] ≈ reference.pupils[j] rtol=3e-5
            @test mirrors[end] == reference.mirrors[j]
        end
    end
    change = 4_000_000 ÷ period
    @test all(iszero, mirrors[1:change])
    @test !iszero(mirrors[change + 1])
    @test all(==(mirrors[change + 1]), mirrors[change + 1:samples])
    @test mirrors[samples + 1] ≈ -1.5f0 .* mirrors[change + 1] rtol=1e-5
    @test all(==(last(mirrors)), mirrors[samples + 1:end])
    return (; frames, pupils, mirrors)
end

function check_replay!(run, commands, expected)
    result = check_pair!(run, commands)
    errors = map(result.frames, expected.frames) do frame, ref
        compare(frame, ref; image_rtol=1e-4, flux_rtol=2e-5)
    end
    println("parity ", run.sample_at, " ", maximum(e -> e.image_error, errors),
        " ", maximum(e -> e.flux_error, errors))
    # Drop a partially accumulated exposure, then repeat the entire pair.
    EP.step_clocked_source!((args...) -> error("early emission"), run.science,
        last(commands); generation=UInt64(1))
    @test check_pair!(run, commands) == result
    @test check_pair!(separate_submissions(run), commands) == result
    return nothing
end

function expose!(emit::F, run, command) where {F}
    for _ in 1:run.samples
        EP.step_clocked_source!(emit, run.science, command; generation=UInt64(1))
    end
end

function record!(times, emit::F, run, command) where {F}
    before = AllocStats.alloc_bytes
    host = @allocated for i in eachindex(times)
        start = time_ns()
        expose!(emit, run, command)
        times[i] = time_ns() - start
    end
    device = AllocStats.alloc_bytes - before
    return (; host, device)
end

function benchmark!(runs, command; labels=nothing)
    buffers = map(_ -> zeros(Int, 8, 8), runs)
    emit, counts = count_exposures()
    for (run, times) in zip(runs, buffers)
        reset_run!(run)
        for _ in 1:8
            expose!(emit, run, command)
        end
        record!(view(times, :, 1), emit, run, command)
        check_matched_frames!(counts, 16)
    end
    if TRACE
        capture() do
            for (label, run) in zip(("endpoint", "midpoint"), runs)
                for _ in 1:2
                    mark(label) do
                        expose!(emit, run, command)
                    end
                end
            end
        end
        return check_matched_frames!(counts, 4)
    end
    for block in 1:8, slot in eachindex(runs)
        i = mod1(block + slot - 1, length(runs))
        # Switching modes changes stream ownership of the shared arrays.
        # Exercise both chopping phases on the selected streams before timing.
        for _ in 1:2
            expose!(emit, runs[i], command)
        end
        check_matched_frames!(counts, 2)
        bytes = record!(view(buffers[i], :, block), emit, runs[i], command)
        @assert bytes.host == bytes.device == 0 (block, i, bytes)
        check_matched_frames!(counts, 8)
    end
    for (i, (run, times)) in enumerate(zip(runs, buffers))
        mode = run.science.plant.frames === nothing ? "separate" : "combined"
        isnothing(labels) || (mode = labels[i])
        println("timing ", mode, " ", run.sample_at, " ", run.samples, " ", median(times) / 1e6,
            " ", quantile(vec(times), 0.95) / 1e6, " ", join(vec(times), ','))
    end
end

function clocked_exposures()
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    directory = joinpath(abspath(SIMULATIONS), "spiders")
    target = Backends.compute_device(DeviceArray(zeros(Float32, 1)))
    prepare(target) = (clocked_plant(directory, target, 10, :endpoint),
        clocked_plant(directory, target, 5, :midpoint))
    gpu = prepare(target)
    commands = probe_commands(first(gpu).science)
    if !TRACE
        cpu = prepare(CPU)
        reference = check_pair!(first(cpu), commands)
        mid = check_pair!(last(cpu), commands, reference)
        check_replay!(first(gpu), commands, reference)
        check_replay!(last(gpu), commands, mid)
        for (a, b) in zip(mid.frames, reference.frames)
            println("quadrature ", norm(a - b) / norm(b), " ", abs(sum(Float64, a) / sum(Float64, b) - 1))
        end
    end
    runs = TRACE ? gpu : (map(separate_submissions, gpu)..., gpu...)
    benchmark!(runs, commands[2])
end

if abspath(PROGRAM_FILE) == @__FILE__
    @testset "Clocked optical exposure sampling" begin
        clocked_exposures()
    end
end
