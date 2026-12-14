# An optical extension supplies the captured comparison of live, non-pupil
# inputs. Identical staging already establishes equality of both pupil planes.
_prepare_coordinated_frames(owner, plant) = nothing

function _supports_frame_response(observation)
    response = _observation_response(observation)
    response === nothing && return true
    graph = response.graph
    return graph.execution isa _PreparedCapturedGraphExecution &&
        isempty(graph.delayed_links) && length(graph.nodes) == 1 &&
        only(values(graph.nodes)).owner isa _FrameDetectorAcquisitionOwner
end

function _frame_path(graph, observation, executions, start, period)
    kind = haskey(observation, :chopping) ?
        _chopped_image_kind(observation.chopping, start, period) : nothing
    if kind === :unfringed
        return (; graph=observation.chopping.unfringed, execution=last(executions), kind)
    end
    return (; graph, execution=first(executions), kind)
end

function _frame_readout(path, observation)
    execution = path.execution
    response = _observation_response(observation)
    return response === nothing ? (execution.finish,) :
        (execution.finish_response, response.graph.execution.captured)
end

function _frame_acquisition(path, observation)
    return (path.execution.accumulate_full, _frame_readout(path, observation)...,
        path.execution.clear)
end

function _frame_paths(prepared, start, period)
    return map(values(prepared.graphs), values(prepared.observations),
            values(prepared.exposure_execution)) do branch, observation, executions
        _frame_path(branch, observation, executions, start, period)
    end
end

function _capture_external_frame(prepared, comparison, start, period)
    propagation = prepared.propagation
    graph = propagation.graph
    observations = values(prepared.observations)
    paths = _frame_paths(prepared, start, period)
    responses = Tuple(o.response.graph for o in observations if _observation_response(o) !== nothing)
    branches = map(path -> path.graph, paths)
    # A valid crop can hide a nonfinite raw pixel. Failed optical graphs
    # must reset before reuse, so unselected paths have clear flags.
    pixel_flags = Tuple((node.owner.validation.device, 2) for g in (graph, branches...)
        for node in values(g.nodes) if node.owner isa _PixelIntegrationOwner)
    status = allocate_device_array(graph.target, UInt8, 3)
    host = FixedSizeVector{UInt8,Vector{UInt8}}(undef, length(status))
    optics = (; checks=comparison === nothing ? () : (comparison.graph,),
        flags=comparison === nothing ? () : ((comparison.device, 0),),
        pass=(graph.execution.captured,),
        fail=map(branch -> branch.execution.captured, branches))
    # Only a successful shared propagation can replace branch products.
    # The first decision byte is zero exactly when the live inputs match.
    publish = (; checks=(), flags=((view(status, 1:1), 0), pixel_flags...),
        pass=(propagation.publication.capture,), fail=())
    # Validate every selected product before advancing any detector or RNG.
    acquisition = (; checks=map(path -> path.execution.validate, paths),
        flags=(map(path -> (path.execution.validation, 0), paths)..., pixel_flags...),
        pass=Tuple(child for (path, observation) in zip(paths, observations)
            for child in _frame_acquisition(path, observation)), fail=())
    captured = Backends._capture_conditional_graph(graph.context, status,
        (optics, publish, acquisition))
    states = map(g -> g.state, (graph, branches..., responses...))
    return (; graph, paths, branches, responses, states, captured, status, host)
end

function _prepare_external_frames(propagation, plant)
    graph = propagation === nothing ? first(plant.graphs) : propagation.graph
    graph.execution isa _PreparedCapturedGraphExecution || return nothing
    Backends._supports_conditional_graphs(graph.context) || return nothing
    period = first(plant.exposures).duration_ns
    all(e -> e.duration_ns == period, values(plant.exposures)) || return nothing
    all(_supports_frame_response, values(plant.observations)) || return nothing
    all(e isa _ExternalExposureExecution for variants in values(plant.exposure_execution)
        for e in variants) || return nothing
    propagation === nothing && return _prepare_external_samples(plant)
    owner = prepared_graph_node(graph, Val(:propagation))
    return _prepare_coordinated_frames(owner, plant)
end

function _capture_external_frames(plant, comparison)
    period = first(plant.exposures).duration_ns
    return _with_prepared_device_execution_context(plant.propagation.graph.context) do
        even = _capture_external_frame(plant, comparison, 0, period)
        chopped = any(o -> haskey(o, :chopping), values(plant.observations))
        odd = chopped ? _capture_external_frame(plant, comparison, period, period) : even
        return (; even, odd)
    end
end

_external_frame(frames, sample) = iseven(div(sample.start, sample.finish - sample.start)) ?
    frames.even : frames.odd

_enqueue_external_frame!(frame, context, ::Nothing) =
    _launch_prepared_device_graph!(frame.captured, context)

function _commit_external_optics!(frame, propagation)
    propagation.state.shared = iszero(frame.host[1])
    _check_pixel_flux(iszero(frame.host[2] & 0x04))
    if propagation.state.shared
        GraphCore._commit_graph_step!(propagation.graph.state)
    else
        map(frame.branches) do branch
            GraphCore._commit_graph_step!(branch.state)
        end
    end
    return nothing
end

# Both coordinated frames and independent samples reserve their child graphs
# until one completion wait. The last decision byte gates detector acquisition.
function _replay_external_frame!(frame, propagation, span=nothing)
    context = frame.graph.context
    foreach(GraphCore._check_graph_submission, frame.states)
    # Tuple mapping specializes the distinct detector and branch owners.
    map(frame.responses) do response
        GraphCore._preflight_prepared_graph_execution!(response.execution, response.nodes)
    end
    # Until the device returns its decisions either route may own the buffers.
    foreach(GraphCore._reserve_graph_step!, frame.states)
    try
        _with_prepared_device_execution_context(context) do
            _enqueue_external_frame!(frame, context, span)
            Backends._copy_prepared_device_buffer!(context, parent(frame.host), frame.status)
            _synchronize_context_blocking!(context)
        end
        _commit_external_optics!(frame, propagation)
        if iszero(last(frame.host))
            map(frame.responses) do response
                GraphCore._complete_prepared_graph_execution!(response.execution, response.nodes)
                GraphCore._commit_graph_step!(response.state)
            end
        end
    catch
        # Device failure can leave either route partially written.
        foreach(state -> state.failed = true, frame.states)
        GraphCore._drain_failed_graph_submission!(frame.graph)
        rethrow()
    finally
        foreach(state -> state.pending = false, frame.states)
    end
    _check_intensity_flags(last(frame.host))
    return nothing
end

function _frame_pitches(frame, prepared)
    # Resolve all scalar pitches before any detector can advance. A read-only
    # sampling query can still fail, for example on rectangular output pixels.
    return map(frame.paths, prepared.sampling_nodes) do path, node
        optical_sampling_m(prepared_graph_node(path.graph, node))
    end
end

function _step_external_frame!(prepared, sample)
    frame = _external_frame(prepared.frames, sample)
    pitches = _frame_pitches(frame, prepared)
    _stage_external_branches!(prepared)
    _replay_external_frame!(frame, prepared.propagation)
    for exposure in values(prepared.exposures)
        exposure.sequence += 1
        exposure.start_ns = exposure.next_ns = sample.finish
    end
    return pitches
end

function _publish_external_image!(emit::F, name, path, sampling, exposure, observation,
        timestamp, generation) where {F}
    metadata = _exposure_metadata(timestamp, ModelDuration(exposure.duration_ns), generation,
        exposure.sequence, sampling, path.kind)
    response = _observation_response(observation)
    _with_prepared_device_execution_context(path.graph.context) do
        if response === nothing
            emit(name, exposure.image, metadata)
        else
            emit(name, graph_output(response.graph, response.output),
                merge(metadata, (; quantity=:detector_frame, frame_schema=response.frame_schema)))
        end
    end
    return nothing
end

function _publish_external_frame!(emit::F, prepared, sample, pitches) where {F}
    frame = _external_frame(prepared.frames, sample)
    map(keys(prepared.graphs), frame.paths, pitches, values(prepared.exposures),
            values(prepared.observations)) do name, path, sampling, exposure, observation
        _publish_external_image!(emit, name, path, sampling, exposure, observation,
            sample.timestamp, sample.generation)
    end
    return nothing
end
