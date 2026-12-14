# Optical exposure integration only, with alternating SCC phases, fixed DM
# and no detector noise. Retain each pupil once for all quadrature rules.
include("fidelity.jl")

function exposure_source(path, period, subdivisions=1)
    declaration = IC.load_simulation(path)
    @test declaration.document["frame_period_s"] == period
    configured = IC.settings(declaration)
    document = IC.graph_document(declaration, configured; simulation_graph="source")
    screen = only(n for n in document["nodes"] if n["type"] == "spatial_ao_residual_f32")
    @test screen["config"]["atmosphere_step"] == period
    # Step the source graph directly. Only the duration passed to the
    # moving atmosphere changes. Leave the on-disk application untouched.
    screen["config"]["atmosphere_step"] = period / subdivisions
    graph = IC.prepare_system((; declaration, configured, document);
        target=B.HostComputeDevice(), execution=StreamGraphExecution()).graph
    reset_graph!(graph)
    fill!(graph_input(graph, :command), 0)
    return graph
end

function next_pupil!(source, amplitude)
    step_graph!(source)
    dm_opd = graph_output(source, :dm_opd)
    @test iszero(dm_opd)
    return (; pupil_opd=permutedims(graph_output(source, :pupil_opd)),
        dm_opd, pupil_amplitude=amplitude)
end

function rolling_signal(frames)
    # Columns alternate F, U, F, U. Keep the same sign for every rolling pair.
    return diff(frames; dims=2) .* transpose([isodd(i) ? -1 : 1 for i in 1:size(frames, 2)-1])
end

function exposure_sampling(root, counts; midpoints=false)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    program = "fitted-no-ghosts"
    path = joinpath(root, "generated", program, "definition.yaml")
    mask = fitted_region(root, program)
    declaration = IC.load_simulation(path)
    amplitude = IC.binding_values(declaration, IC.settings(declaration),
        declaration.document["bindings"]["pupil_amplitude"])
    target = B.compute_device(CUDA.zeros(Float32, 1))
    cameras = map(("scc", "scc_unfringed")) do branch
        system = IC.prepare_system(path; simulation_graph=branch, target,
            execution=CapturedGraphExecution())
        runner(system.graph)
        return system.graph
    end
    # A second time grid supplies both the midpoint and the end of each
    # subinterval. Every rule uses exactly n optical samples per exposure.
    resolution = last(counts)
    steps = midpoints ? 2resolution : resolution
    @assert all(n -> resolution % n == 0, counts)
    master = exposure_source(joinpath(root, "simulation", "definition.yaml"), 0.001, steps ÷ 10)
    held = exposure_source(path, 0.010)
    exposures = 32
    integrated = map(_ -> zeros(count(mask), exposures), counts)
    centered = midpoints ? map(similar, integrated) : ()
    coarse = similar(first(integrated))
    first_sample = similar(coarse)
    samples = similar(coarse, size(coarse, 1), steps)
    first_difference = 0.0
    last_difference = 0.0
    pupil_power = 0.0
    for frame in 1:exposures
        camera = cameras[isodd(frame) ? 1 : 2]
        actual = next_pupil!(held, amplitude)
        coarse[:, frame] = response!(camera, actual)[mask]
        for i in 1:steps
            probe = next_pupil!(master, amplitude)
            samples[:, i] = response!(camera, probe)[mask]
            if i == steps ÷ 10
                first_difference += sum(abs2, actual.pupil_opd - probe.pupil_opd)
            elseif i == steps
                last_difference += sum(abs2, actual.pupil_opd - probe.pupil_opd)
                pupil_power += sum(abs2, actual.pupil_opd)
            end
        end
        # The moving screen advances before rendering. Match its physical
        # epoch at the end of each subinterval. Also report the first
        # sample convention used by the earlier integration experiment.
        first_sample[:, frame] = samples[:, steps ÷ 10]
        for (n, frames) in zip(counts, integrated)
            stride = steps ÷ n
            frames[:, frame] = vec(sum(samples[:, stride:stride:steps]; dims=2)) / n
        end
        for (n, frames) in zip(counts, centered)
            stride = steps ÷ n
            indices = (stride ÷ 2):stride:steps
            @test length(indices) == n && first(indices) + last(indices) == steps
            frames[:, frame] = vec(sum(samples[:, indices]; dims=2)) / n
        end
    end
    @test last_difference < first_difference
    @test relative_error(coarse, first(integrated)) < 5e-4
    println("source_clock ", steps, " ", sqrt(first_difference / pupil_power), " ",
        sqrt(last_difference / pupil_power))
    reference = midpoints ? last(centered) : last(integrated)
    signal = rolling_signal(reference)
    @test !iszero(diff(signal; dims=2))
    center(x) = x .- sum(x; dims=2) ./ size(x, 2)
    function compare(rule, n, frames)
        trial = rolling_signal(frames)
        errors = (relative_error(frames, reference), relative_error(trial, signal),
            relative_error(center(trial), center(signal)))
        @test all(isfinite, errors)
        println("exposure ", join((steps, rule, n, errors...), ','))
    end
    compare("first_ms", 1, first_sample)
    compare("held_clock", 1, coarse)
    for (n, frames) in zip(counts, integrated)
        compare("end", n, frames)
    end
    for (n, frames) in zip(counts, centered)
        compare("midpoint", n, frames)
    end
end

@testset "Fitted main beam exposure sampling" begin
    root = joinpath(abspath(only(ARGS)), "spiders")
    exposure_sampling(root, (1, 2, 5, 10))
    exposure_sampling(root, (1, 2, 5, 10, 20, 40))
    exposure_sampling(root, (1, 2, 5, 10, 20, 40); midpoints=true)
end
