# Hold the optical inputs fixed and change only which route the captured
# comparison selects. Neither capture changes a live DM or pupil buffer.
include("../../../test/spiders_external_pupil.jl")
const Ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

function independent_control(plant, graph)
    owner = AG.prepared_graph_node(graph, :propagation)
    reference = first(owner.inputs)
    @assert all(input -> Array(input.dm_opd) == Array(reference.dm_opd), owner.inputs)
    # Use an unequal private array only in the comparator. The same comparison
    # and routing kernels run, but the ordinary branch graphs see identical DMs.
    mismatch = copy(reference.dm_opd)
    mismatch .+= 1f0
    CUDA.synchronize()
    comparison = (merge(reference, (; dm_opd=mismatch)), Base.tail(owner.inputs)...)
    validation = Ext._prepare_shared_train_validation(graph.target, comparison)
    frames = AG._capture_external_frames(plant, validation.runtime)
    other = AG.PreparedExternalPupil(plant.graphs, plant.exposures, plant.pupil_opd,
        plant.pupil_amplitude, plant.observations, plant.input_names, plant.propagation,
        plant.exposure_execution, plant.sampling_nodes, plant.readonly_sampling,
        frames, plant.state)
    return other, validation
end

function camera_pair(plant, pupil, amplitude, period, first_sequence)
    images = Matrix{Float32}[]
    function emit(name, image, metadata)
        push!(images, Array(image))
        return nothing
    end
    for sequence in first_sequence:first_sequence+1
        submit_pupil!(emit, plant, pupil, amplitude, period, sequence)
    end
    @assert length(images) == 4 && images[2] != images[4]
    return images
end

function paired_replay!(plant, pupil, amplitude, period, graph)
    other, validation = independent_control(plant, graph)
    GC.@preserve validation begin
        reference = camera_pair(plant, pupil, amplitude, period, 5)
        @assert AG.optical_execution_graph(plant, :llowfs) === graph
        result = camera_pair(other, pupil, amplitude, period, 7)
        @assert AG.optical_execution_graph(other, :llowfs) === other.graphs.llowfs
        errors = map(result, reference) do image, expected
            compare(image, expected; image_rtol=1e-4, flux_rtol=2e-5)
        end
        paths = map(p -> matched_submission(p, pupil, amplitude, period), (plant, other))
        for (i, (submit, counts)) in enumerate(paths)
            submit(7 + 2i)
            submit(8 + 2i)
            check_matched_frames!(counts, 2)
        end
        times = (Int[], Int[])
        allocations = (Int[], Int[])
        sequence = 13
        for round in 1:8, i in (isodd(round) ? (1, 2) : (2, 1))
            block = measure_cuda_frames!(paths[i]..., sequence, 32)
            @assert block.device == 0
            push!(allocations[i], block.host)
            @assert (AG.optical_execution_graph(plant, :llowfs) === graph) == (i == 1)
            append!(times[i], block.elapsed_ns)
            sequence += WARMUP_FRAMES + 32
        end
        if TRACE
            capture() do
                for index in sequence:sequence+3
                    mark(() -> paths[1][1](index), "spiders_matched")
                end
                for index in sequence+4:sequence+5
                    mark(() -> paths[2][1](index), "spiders_independent")
                end
            end
            check_matched_frames!(paths[1][2], 4)
            check_matched_frames!(paths[2][2], 2)
        end
        return (; shared_ns=first(times), independent_ns=last(times),
            trace_steps=TRACE ? 6 : 0, shared_host_bytes=first(allocations),
            independent_host_bytes=last(allocations),
            device_bytes=0, paired_image_error=maximum(e -> e.image_error, errors),
            paired_flux_error=maximum(e -> e.flux_error, errors))
    end
end

function check_fields!(sequence, shared, active, coordinated, graphs, reference)
    owner = AG.prepared_graph_node(coordinated, :propagation)
    prefix = Ext._scalar_train(owner.prefix)
    if sequence == 1
        @assert !isnothing(prefix.workspace.execution)
        @assert all(b -> isnothing(Ext._scalar_train(b.owner).workspace.execution), owner.branches)
    end
    # The shared route publishes all three branches, including the idle phase.
    # An independent submission updates only the two active products.
    for (i, key) in enumerate((:llowfs, :scc, :scc))
        shared || i in (1, active) || continue
        path = shared ? owner.branches[i].owner : AG.prepared_graph_node(graphs[i], key)
        cpu = AG.prepared_graph_node(reference[i], key)
        actual = Array(Ext._scalar_train(path).workspace.wavefront.field)
        expected = Ext._scalar_train(cpu).workspace.wavefront.field
        error = norm(actual - expected) / norm(expected)
        energy = abs(sum(z -> abs2(ComplexF64(z)), actual) /
            sum(z -> abs2(ComplexF64(z)), expected) - 1)
        @assert error < 1e-4 && energy < 2e-5
        @info "Branch field" sequence shared i error energy
    end
end

main(BACKEND, SIMULATIONS, paired_replay!; observe_fields! = check_fields!)
