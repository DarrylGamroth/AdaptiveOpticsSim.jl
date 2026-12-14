# Compare alternative optical computations on the fitted clocked camera grids.
# These experiments change neither the instrument definition nor device policy.
# Run with julia --project=benchmarks/cuda/instruments optical_execution.jl SIMULATIONS
include("fidelity.jl")
const Ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

# Only the representation of a phase may differ. Keep all production cached
# optics and their grouping when using the smaller axis tables.
function axis_execution(owner, target)
    train = Ext._scalar_train(owner)
    planes = train.workspace.execution
    axes = Ext._prepare_train_execution(train, target, Val(:axes))
    isnothing(axes) && return nothing
    factors = [p for s in axes.segments if s isa Ext.TrainPropagationSegment
        for p in s.propagation]
    index = 0
    segments = map(planes.segments) do s
        s isa Ext.TrainPropagationSegment || return s
        propagation = map(s.propagation) do original
            index += 1
            trial = factors[index]
            @assert original.direction == trial.direction && original.scale == trial.scale
            @assert trial.field === original.field
            for key in (:before, :transfer, :after)
                a, b = getproperty(original, key), getproperty(trial, key)
                @assert size(a) == size(b) && (isempty(a) || all(a .== b))
            end
            trial
        end
        Ext.TrainPropagationSegment(propagation, s.multipliers, s.tail)
    end
    @assert index == length(factors)
    bytes(plan) = sum(Ext._phase_bytes(phase)
        for s in plan.segments if s isa Ext.TrainPropagationSegment
        for p in s.propagation for phase in (p.before, p.transfer, p.after))
    trial = Ext.PreparedTrainExecution(segments, planes.geometry, planes.field,
        planes.empty, planes.phase)
    println("phase tables ", bytes(planes), " -> ", bytes(trial))
    return trial
end

# A batch is eligible only for an independent final prefix group with the
# same transform directions. Keep the per-plane masks, phases and gains.
struct AnchorBatch{M,A,F,I,V,O}
    merge::M
    fields::A
    forward::F
    backward::I
    planes::V
    offsets::O
end

function anchor_batch(owner, merge)
    w, paths = owner.workspace, owner.plan.paths
    offsets = Int[]
    offset = 0
    for (i, path) in enumerate(paths)
        schedule, from_entrance = merge.prefixes[i]
        group = merge.steps[schedule.last]
        @assert from_entrance && group.kind == Ext.ExecutePropagationGroup && group.cache == 0
        @assert path.prefix[group.index].kind == Ext.PathMultiply
        @assert all(step -> step.kind != Ext.StoreCheckpoint,
            merge.steps[schedule.first:schedule.last])
        push!(offsets, offset)
        offset += length(path.prefix) + length(path.closed) + length(path.only)
    end
    fields = similar(w.field, size(w.field)..., length(paths))
    planes = [view(fields, :, :, i) for i in eachindex(paths)]
    println("batch scratch ", sizeof(fields))
    return AnchorBatch(merge, fields, B.plan_fft_backend!(fields, (1, 2)),
        B.plan_bfft_backend!(fields, (1, 2)), Tuple(planes), Tuple(offsets))
end

function execute_batch!(batch, owner, index)
    w = owner.workspace
    transform(i) = w.propagation[batch.offsets[i] + index]
    direction = transform(1).direction
    @assert all(i -> transform(i).direction == direction, eachindex(batch.planes))
    if direction == 1 || direction == 2
        B.enqueue_fft_plan!(batch.fields, batch.forward)
    end
    if direction == 2
        for (i, field) in enumerate(batch.planes)
            Proper._propagation_transfer_kernel!(B.execution_style(field).backend, (16, 16))(
                field, transform(i).transfer; ndrange=size(field))
        end
    end
    if direction == -1 || direction == 2
        B.enqueue_fft_plan!(batch.fields, batch.backward)
    end
end

function Ext._compiled_paths_node_product!(owner, product, batch::AnchorBatch)
    w, paths, merge = owner.workspace, owner.plan.paths, batch.merge
    backend = B.execution_style(w.field).backend
    shape = size(w.field)
    shift = fld(first(shape), 2)
    group = merge.steps[first(merge.prefixes)[1].last]
    start = group.index + 1
    Ext._compiled_paths_map_entrance!(owner)
    for (i, path) in enumerate(paths)
        schedule = merge.prefixes[i][1]
        @assert merge.steps[schedule.last] == group
        prefix = Ext.PathSequenceExecution(schedule.first, schedule.last - 1)
        B.copyto_backend_async!(w.field, path.entrance)
        Ext._compiled_paths_execute_schedule!(owner, path.prefix, batch.offsets[i], prefix, merge.steps)
        mask = path.prefix[group.index].array
        edge = Ext._compiled_paths_edge(w.edge_multiplier, path.prefix[start])
        initial = w.propagation[batch.offsets[i] + start]
        Proper._propagation_pack_kernel!(backend, (16, 16))(
            batch.planes[i], w.field, (mask, edge), initial.before, shift; ndrange=shape)
    end
    execute_batch!(batch, owner, start)
    prior = start
    for j in (start + 1):group.stop
        paths[1].prefix[j].kind == Ext.PathMultiply && continue
        for (i, path) in enumerate(paths)
            @assert path.prefix[j].kind == paths[1].prefix[j].kind
            mask = j == prior + 1 ? nothing : path.prefix[j - 1].array
            edge = Ext._compiled_paths_edge(w.edge_multiplier, path.prefix[j])
            previous = w.propagation[batch.offsets[i] + prior]
            next = w.propagation[batch.offsets[i] + j]
            gain = Ext._compiled_paths_branch_gain(path.prefix[prior])
            Proper._propagation_join_kernel!(backend, (16, 16))(
                batch.planes[i], previous.after, previous.scale, gain,
                (mask, edge), next.before, shift; ndrange=shape)
        end
        execute_batch!(batch, owner, j)
        prior = j
    end
    for (i, path) in enumerate(paths)
        last = w.propagation[batch.offsets[i] + group.stop]
        gain = Ext._compiled_paths_branch_gain(path.prefix[group.stop])
        Proper._propagation_unpack_kernel!(backend, (16, 16))(
            w.field, batch.planes[i], last.after, last.scale, gain, cld(first(shape), 2);
            ndrange=shape)
        Ext._propagate_scc_field!(owner, path, batch.offsets[i] + length(path.prefix),
            i, merge, product)
    end
    return Ext._compiled_paths_finish_merged!(owner, product, merge)
end

function trials(capture, graph, target, ::Val{:llowfs})
    owner = AG.prepared_graph_node(graph, :llowfs)
    pixel = AG.prepared_graph_node(graph, :camera_pixels)
    axes = axis_execution(owner, target)
    isnothing(axes) && error("Phase coefficients do not admit exact axis reconstruction")
    function capture_train(execution)
        return capture() do
            Ext._step_train_execution!(owner, execution)
            AG.enqueue_captured_graph_node!(pixel)
        end
    end
    return (; planes=capture_train(Ext._scalar_train(owner).workspace.execution),
        axes=capture_train(axes))
end

function trials(capture, graph, target, ::Val{:scc})
    owner = AG.prepared_graph_node(graph, :scc)
    product, merge = owner.selection
    @assert !isnothing(merge)
    batch = anchor_batch(owner.propagation, merge)
    function capture_path(selection)
        return capture() do
            Ext._enqueue_compiled_paths_inputs!(B.execution_style(owner.inputs.dm_opd), owner)
            Ext._enqueue_compiled_paths_node!(owner, selection)
        end
    end
    return (; serial=capture_path(owner.selection), batch=capture_path((product, batch)))
end

function planes(graph, ::Val{:llowfs})
    owner = AG.prepared_graph_node(graph, :llowfs)
    return (Ext._scalar_train(owner).workspace.wavefront.field,)
end

function planes(graph, ::Val{:scc})
    owner = AG.prepared_graph_node(graph, :scc)
    return first(Ext._compiled_paths_selected_output(owner.propagation, first(owner.selection)))
end

function record_optics!(times, operation)
    before = C.alloc_stats.alloc_bytes
    host = @allocated for i in eachindex(times)
        start = time_ns()
        Proper.launch_cuda_graph!(operation)
        CUDA.synchronize(; blocking=true)
        times[i] = time_ns() - start
    end
    return (; host, device=C.alloc_stats.alloc_bytes - before)
end

function measure_optics!(label, operations)
    times = map(_ -> zeros(Int, 16, 8), operations)
    for (operation, samples) in zip(operations, times)
        record_optics!(view(samples, :, 1), operation)
    end
    for block in 1:8, slot in 1:2
        i = mod1(block + slot - 1, 2)
        bytes = record_optics!(view(times[i], :, block), operations[i])
        @test bytes.host == bytes.device == 0
    end
    for (key, operation) in pairs(operations)
        kernels = count(n -> C.nodetype(n) == C.CU_GRAPH_NODE_TYPE_KERNEL,
            C.nodes(operation.graph))
        samples = vec(times[key])
        println("timing ", label, " ", key, " ", kernels, " ", median(samples) / 1e6,
            " ", quantile(samples, 0.95) / 1e6, " ", join(samples, ','))
    end
    flush(stdout)
end

function compare_optics(definition, branch, probes)
    target = B.compute_device(CUDA.zeros(Float32, 1))
    kind = branch == "llowfs" ? Val(:llowfs) : Val(:scc)
    cpu = IC.prepare_system(definition; simulation_graph=branch,
        target=B.HostComputeDevice(), execution=StreamGraphExecution()).graph
    gpu = IC.prepare_system(definition; simulation_graph=branch, target,
        execution=CapturedGraphExecution()).graph
    @test captured_graph_node_count(gpu) == length(gpu.nodes)
    response!(gpu, first(probes))
    operations = B._with_prepared_device_execution_context(gpu.context) do
        trials(Proper.prepare_cuda_graph, gpu, target, kind)
    end
    images = map(probes) do probe
        reference = response!(cpu, probe)
        fields = map(Array, planes(cpu, kind))
        baseline = response!(gpu, probe)
        results = B._with_prepared_device_execution_context(gpu.context) do
            map(operations) do operation
                for field in planes(gpu, kind)
                    fill!(field, ComplexF32(NaN))
                end
                fill!(graph_output(gpu, :intensity), Float32(NaN))
                Proper.launch_cuda_graph!(operation)
                CUDA.synchronize()
                image = Float64.(Array(graph_output(gpu, :intensity)))
                field = maximum(map(relative_error, map(Array, planes(gpu, kind)), fields))
                flux = abs(sum(image) / sum(reference) - 1)
                error = relative_error(image, reference)
                @test field < 5e-4 && error < 1e-4 && flux < 2e-5
                println("errors ", branch, " ", field, " ", error, " ", flux)
                image
            end
        end
        @test first(results) == baseline
        @test relative_error(last(results), baseline) < 1e-4
        (; reference, baseline, trial=last(results))
    end
    reset_graph!(gpu)
    @test response!(gpu, first(probes)) == first(images).baseline
    B._with_prepared_device_execution_context(gpu.context) do
        Proper.launch_cuda_graph!(last(operations))
        CUDA.synchronize()
        @test Array(graph_output(gpu, :intensity)) == first(images).trial
        measure_optics!(branch, operations)
    end
    return images
end

function optical_execution(root)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    definition = joinpath(root, "generated", "fitted-no-ghosts", "definition.yaml")
    probes = camera_probes(root)
    @testset "Captured camera computations" begin
        compare_optics(definition, "llowfs", probes)
        fringed = compare_optics(definition, "scc", probes)
        unfringed = compare_optics(definition, "scc_unfringed", probes)
        selected = fitted_region(root, "fitted-no-ghosts")
        for (a, b) in zip(fringed, unfringed)
            reference = (a.reference - b.reference)[selected]
            for key in (:baseline, :trial)
                difference = (a[key] - b[key])[selected]
                error = relative_error(difference, reference)
                println("fringe ", key, " ", error)
                @test error < 1e-3
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    optical_execution(joinpath(abspath(only(ARGS)), "spiders"))
end
