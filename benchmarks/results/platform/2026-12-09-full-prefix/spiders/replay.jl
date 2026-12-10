# Keep the matched submission, independent CPU oracles, and allocation probes
# from the shared-focus experiment. This driver supplies the entry point.
include(joinpath(@__DIR__, "../../2026-12-09-spiders-prefix-phase/replay.jl"))

const VARIANT = ENV["AOS_PREFIX_VARIANT"]
const execution_evidence = Ref{NamedTuple}()

runtime_opd_index(::ProperExt.TrainRuntimeOPD{I}) where {I} = I

function verify_prefix!(coordinated, graphs)
    owner = AG.prepared_graph_node(coordinated, :propagation)
    prefix = owner.prefix.train
    @assert length(prefix.plan.steps) == 20
    @assert hasproperty(owner, :prefix_execution) == (VARIANT == "candidate")
    execution = hasproperty(owner, :prefix_execution) ? owner.prefix_execution : nothing
    use_prepared = VARIANT == "candidate" && Accelerator !== nothing
    capture_nodes = captured_graph_node_count(coordinated)
    @assert capture_nodes == (Accelerator === nothing ? 0 : 4)
    @assert (execution isa ProperExt.PreparedTrainExecution) == use_prepared
    independent_prepared = map(OPTICAL_NODE_NAMES, graphs) do name, graph
        path = AG.prepared_graph_node(graph, name)
        path.train.workspace.execution !== nothing
    end
    segment_count = propagation_count = multiplier_count = cache_bytes = 0
    runtime_step_indices = Int[]
    if use_prepared
        @assert execution.field === prefix.workspace.wavefront.field
        @assert execution.field === Proper.fft_workspace(prefix.workspace.context).scratch
        @assert ProperExt._wavefront_geometry(prefix.workspace.wavefront) == execution.geometry
        @assert (execution === prefix.workspace.execution) == (BACKEND == "cuda")
        @assert BACKEND != "amdgpu" || all(!, independent_prepared)
        cache_bytes = prefix.plan.resolution * sizeof(Int32)
        for segment in execution.segments
            if segment isa ProperExt.TrainRuntimeOPD
                push!(runtime_step_indices, runtime_opd_index(segment))
                continue
            end
            @assert segment isa ProperExt.TrainPropagationSegment
            segment_count += 1
            propagation_count += length(segment.propagation)
            masks = (Iterators.flatten(segment.multipliers)..., segment.tail...)
            multiplier_count += length(masks)
            cache_bytes += sum(mask -> sizeof(parent(mask)), masks; init=0)
            for propagation in segment.propagation, phase in
                    (propagation.before, propagation.transfer, propagation.after)
                storage = Proper._propagation_phase_storage(phase)
                storage === nothing || (cache_bytes += sizeof(storage))
            end
        end
        @assert runtime_step_indices == [9]
        logical_propagations = count(step -> step.op in (:propagate, :propagate_to_focus),
            prefix.plan.steps)
        @assert segment_count == 2 && propagation_count >= logical_propagations
        @assert logical_propagations + multiplier_count + length(runtime_step_indices) ==
            length(prefix.plan.steps)
        @assert cache_bytes <= 128 * 1024 * 1024
    end
    execution_evidence[] = (; variant=VARIANT, uses_prepared_prefix=use_prepared,
        forced_amdgpu=use_prepared && BACKEND == "amdgpu", capture_nodes,
        segment_count, propagation_count, multiplier_count, cache_bytes,
        runtime_step_indices, independent_prepared=collect(independent_prepared),
        prefix_steps=collect(string(step.name, " / ", step.op) for step in prefix.plan.steps))
    return nothing
end

function observe_prefix!(sequence, shared, active, coordinated, graphs, reference)
    sequence == 1 && verify_prefix!(coordinated, graphs)
    return record_fields!(sequence, shared, active, coordinated, graphs, reference)
end

function full_prefix_replay!(plant, pupil, amplitude, period, coordinated)
    if TRACE
        trace_replay!(plant, pupil, amplitude, period, coordinated)
    end
    stats = measure_replay!(plant, pupil, amplitude, period, coordinated)
    return (; stats..., prefix_execution=toml_row(execution_evidence[]),
        traced_frames=TRACE ? 4 : 0, proper_source=pathof(Proper),
        package_source=pathof(AdaptiveOpticsSim))
end

main(BACKEND, SIMULATIONS, full_prefix_replay!; observe_fields! = observe_prefix!)
