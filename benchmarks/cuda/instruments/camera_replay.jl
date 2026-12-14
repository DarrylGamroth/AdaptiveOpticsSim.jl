# Compare the native CUDA cache policy with ordinary propagation on the same
# optical and detector grids. Include the complex field before pixel integration.
include("relay.jl")

function camera_frame(graph, amplitude, opd)
    AG.copyto_graph_input!(graph, :pupil_amplitude, amplitude)
    AG.copyto_graph_input!(graph, :pupil_opd, opd)
    step_graph!(graph)
    train = AG.prepared_graph_node(graph, :optics)
    field = train_field(train)
    return (; field=Array(field), image=Array(graph_output(graph, :intensity)))
end
train_field(train) = train.workspace.wavefront.field
train_field(control::CandidateReplay) = train_field(control.owner)

function check_camera(branch, probe, path, frame, reference)
    @test all(isfinite, frame.field)
    @test minimum(frame.image) >= 0
    field = relative_error(frame.field, reference.field)
    image = relative_error(frame.image, reference.image)
    flux = abs(sum(Float64, frame.image) / sum(Float64, reference.image) - 1)
    @test max(field, image) < 5e-4 && flux < 5e-5
    println("comparison ", join((branch, probe, path, field, image, flux), ','))
end

function camera_replay(path, branch, comparison=ordinary_relay)
    target = B.compute_device(CUDA.zeros(Float32, 1))
    execution = CapturedGraphExecution()
    system = IC.prepare_system(path; simulation_graph=branch, target, execution)
    graph = system.graph
    owner = AG.prepared_graph_node(graph, :optics)
    cache = owner.workspace.execution
    @assert !isnothing(cache)
    phases = [phase for segment in cache.segments if segment isa Ext.TrainPropagationSegment
        for p in segment.propagation for phase in (p.before, p.transfer, p.after)]
    @test all(p -> p isa Ext.TrainAxisPhase, phases)
    println("phase_cache ", branch, " bytes=", sum(Ext._phase_bytes, phases))
    flush(stdout)
    control = comparison(system, target, execution)
    cpu = IC.prepare_system(path; simulation_graph=branch).graph
    n = size(graph_input(graph, :pupil_amplitude), 1)
    x = ((1:n) .- (n + 1) / 2) ./ n
    amplitude = Float32.(hypot.(x, transpose(x)) .< 0.5)
    initial = nothing
    first_control = nothing
    for probe in (0.0, 400e-9, -400e-9)
        opd = Float32[probe * (u - 0.4v) for u in x, v in x]
        reference = camera_frame(cpu, amplitude, opd)
        alternative = camera_frame(control, amplitude, opd)
        candidate = camera_frame(graph, amplitude, opd)
        check_camera(branch, probe, "cpu", candidate, reference)
        if comparison === ordinary_relay
            check_camera(branch, probe, "ordinary", candidate, alternative)
        else
            check_camera(branch, probe, "transposed_cpu", alternative, reference)
            check_camera(branch, probe, "transposed_native", alternative, candidate)
        end
        if iszero(probe)
            initial = candidate
            first_control = alternative
        else
            @test candidate.image != initial.image
        end
    end
    reset_graph!(graph)
    @test camera_frame(graph, amplitude, zeros(Float32, n, n)) == initial
    reset_graph!(control)
    @test camera_frame(control, amplitude, zeros(Float32, n, n)) == first_control
    paths = comparison === ordinary_relay ? (; ordinary=runner(control), axes=runner(graph)) :
        (; native=runner(graph), transposed=runner(control))
    measure_graphs(branch, paths; block=8, rounds=8)
end

function cameras(root, comparison=ordinary_relay)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    directory = joinpath(root, "cal2")
    plant = YAML.load_file(joinpath(directory, "simulation", "configuration.yaml"))["plant"]
    path = joinpath(directory, plant["definition"])
    @testset "Large optical grids" begin
        for branch in ("llowfs", "scc", "scc_unfringed")
            GC.gc()
            CUDA.reclaim()
            camera_replay(path, branch, comparison)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    cameras(abspath(only(ARGS)))
end
