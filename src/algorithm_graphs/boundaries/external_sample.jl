# Independent, stateless optical branches can run together if all their
# failures are visible to the device before accumulation. Return one array
# per check (0 = valid, 1 = invalid), () for no checks, or nothing to opt out.
_sample_validation_flags(owner) = nothing
_sample_validation_flags(owner::_PixelIntegrationOwner) = (owner.validation.device,)

struct _ExternalSampleReplay{P,Q}
    even::P
    odd::Q
end

function _independent_sample_buffers(graph, other, input_names)
    # Staging both pupils up front must not overwrite a live input on the
    # other path. The same buffer for the same pupil quantity is safe.
    for name in values(input_names), role in keys(other.inputs)
        pupil = graph_input(graph, name)
        input = graph_input(other, role)
        role == name && input === pupil && continue
        Base.mightalias(pupil, input) && return false
    end
    # Checking intensities after both propagations also requires independent
    # products, including unexported intermediate planes.
    for node in values(graph.nodes), output in values(node.outputs),
            peer in values(other.nodes), buffer in (values(peer.inputs)..., values(peer.outputs)...)
        Base.mightalias(output, buffer) && return false
    end
    return true
end

function _prepare_external_samples(plant)
    graphs = Tuple(g for (name, base) in pairs(plant.graphs)
        for g in _observation_graphs(base, plant.observations[name]))
    for (i, graph) in pairs(graphs)
        graph.execution isa _PreparedCapturedGraphExecution || return nothing
        isempty(graph.delayed_links) || return nothing
        all(n -> _sample_validation_flags(n.owner) !== nothing, values(graph.nodes)) ||
            return nothing
        for (j, other) in pairs(graphs)
            i == j && continue
            # Two outputs from one graph still share a single submission slot.
            graph.state === other.state && return nothing
            _independent_sample_buffers(graph, other, plant.input_names) || return nothing
        end
    end
    period = first(plant.exposures).duration_ns
    return _with_prepared_device_execution_context(first(graphs).context) do
        even = _capture_external_sample(plant, 0, period)
        chopped = any(o -> haskey(o, :chopping), values(plant.observations))
        odd = chopped ? _capture_external_sample(plant, period, period) : even
        return _ExternalSampleReplay(even, odd)
    end
end

function _capture_external_sample(plant, start, period)
    paths = _frame_paths(plant, start, period)
    branches = map(path -> path.graph, paths)
    # Before the boundary all cameras accumulate together. At the boundary
    # the first callback can modify the next camera's intensity or command.
    # Validate all products first, then revalidate each one after user code.
    # Keep the overlap scalars and integrated images on one stream, even when
    # control returns to Julia between cameras or the selected branch changes.
    publisher = first(plant.graphs)
    partial = _capture_sample_stage(publisher, branches, paths, paths, nothing)
    closing = map(Tuple(eachindex(paths)), paths, values(plant.observations)) do i, path, observation
        optics = i == 1 ? branches : ()
        checks = i == 1 ? paths : (path,)
        _capture_sample_stage(publisher, optics, checks, (path,), observation)
    end
    return (; paths, partial, closing)
end

function _capture_sample_stage(graph, branches, checks, integrate, observation)
    status = allocate_device_array(graph.target, UInt8, 1)
    host = FixedSizeVector{UInt8,Vector{UInt8}}(undef, 1)
    optics = map(g -> g.execution.captured, branches)
    flags = Tuple((flag, 2) for g in branches for node in values(g.nodes)
        for flag in _sample_validation_flags(node.owner))
    validation = map(path -> path.execution.validate, checks)
    images = map(path -> (path.execution.validation, 0), checks)
    accumulate = map(path -> path.execution.accumulate, integrate)
    finish = observation === nothing ? () : _frame_readout(first(integrate), observation)
    stage = (; checks=(optics..., validation...), flags=(flags..., images...),
        pass=(accumulate..., finish...), fail=())
    captured = Backends._capture_conditional_graph(graph.context, status, (stage,))
    response = observation === nothing ? nothing : _observation_response(observation)
    responses = response === nothing ? () : (response.graph,)
    states = map(g -> g.state, (branches..., responses...))
    return (; graph, branches, responses, states, integrate, captured, status, host)
end

function _enqueue_external_frame!(stage, context, span::Int64)
    map(stage.integrate) do path
        execution = path.execution
        execution.host_overlap[1] = span
        Backends._copy_prepared_device_buffer!(context, execution.overlap,
            parent(execution.host_overlap))
    end
    _launch_prepared_device_graph!(stage.captured, context)
    map(stage.branches) do graph
        GraphCore._enqueue_prepared_graph_status!(graph.execution, graph.nodes, context)
    end
    return nothing
end

function _commit_external_optics!(stage, ::Nothing)
    # Preserve the original per-node diagnostics for invalid input support
    # and raw pixels outside a valid crop.
    map(stage.branches) do graph
        GraphCore._complete_prepared_graph_execution!(graph.execution, graph.nodes)
        GraphCore._commit_graph_step!(graph.state)
    end
    return nothing
end

_try_external_sample!(emit, prepared, sample, frames) = false
function _try_external_sample!(emit::F, prepared, sample, frames::_ExternalSampleReplay) where {F}
    exposure = first(prepared.exposures)
    start = exposure.start_ns
    period = exposure.duration_ns
    # Leave gaps, partial first exposures and straddling samples to the
    # overlap integrator. Chopping follows exposure time, never sample parity.
    covered = sample.start - start
    total = sample.finish - start
    0 <= covered < total <= period || return false
    all(e -> e.start_ns == start && e.next_ns == sample.start && e.covered_ns == covered,
        values(prepared.exposures)) || return false
    # A chopped pair may have different compiled owners. Pass each concrete
    # phase separately so the compiler never has to box a union of both.
    if iseven(div(start, period))
        _step_external_sample!(emit, prepared, sample, frames.even, total)
    else
        _step_external_sample!(emit, prepared, sample, frames.odd, total)
    end
    return true
end

function _step_external_sample!(emit::F, prepared, sample, frame, total) where {F}
    pitches = _frame_pitches(frame, prepared)
    foreach(GraphCore._check_graph_submission, frame.partial.states)
    map(frame.paths) do path
        _stage_external_pupil!(path.graph, prepared)
    end
    span = sample.finish - sample.start
    if total < first(prepared.exposures).duration_ns
        _replay_external_frame!(frame.partial, nothing, span)
        for e in values(prepared.exposures)
            e.covered_ns = total
            e.next_ns = sample.finish
        end
    else
        map(keys(prepared.graphs), frame.paths, frame.closing, pitches, values(prepared.exposures),
                values(prepared.observations)) do name, path, stage, pitch, e, observation
            _replay_external_frame!(stage, nothing, span)
            e.covered_ns = total
            e.next_ns = sample.finish
            e.sequence += 1
            _publish_external_image!(emit, name, path, pitch, e, observation,
                ModelTimestamp(e.start_ns), sample.generation)
            e.start_ns = sample.finish
            e.covered_ns = 0
            context = stage.graph.context
            _with_prepared_device_execution_context(context) do
                _launch_prepared_device_graph!(path.execution.clear, context, (e.integrated,))
                _synchronize_context_blocking!(context)
            end
        end
    end
    return nothing
end
