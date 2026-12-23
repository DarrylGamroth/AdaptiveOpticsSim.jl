# Coordinated scalar Proper propagation. This is an execution optimization of
# existing independent paths, not an optical authoring or continuation format.
struct SharedOpticalTrainNode{T} end

struct SharedOpticalTrainPlan{P}
    paths::P
    prefix_count::Int
end

struct SharedOpticalTrainOwner{P,B,G,I,V}
    prefix::P
    branches::B
    geometry::G
    inputs::I
    validation::V
end

_shared_port(index, role) = Symbol(:path_, index, :_, role)
_shared_output(index) = Symbol(:path_, index)
_shared_pixels(index) = Symbol(:pixels_, index)

_shared_pixel_configuration(owner, input) = nothing
function _shared_pixel_configuration(owner::AOG._PixelIntegrationOwner, input)
    return owner.input === input ? owner.plan.config : nothing
end

function _shared_path_configuration(graph, train)
    nodes = values(graph.nodes)
    all(node -> isempty(node.parameters), nodes) && length(graph.outputs) == 1 || return nothing
    if length(nodes) == 1
        only(values(graph.outputs)) === train.output || return nothing
        return (; pixels=nothing)
    end
    pixels = _shared_pixel_configuration(last(nodes).owner, train.output)
    pixels === nothing && return nothing
    only(values(graph.outputs)) === last(nodes).outputs.output || return nothing
    return (; pixels)
end

Base.@nospecializeinfer function _same_train_entrance(
        @nospecialize(a::OpticalTrainPlan), @nospecialize(b::OpticalTrainPlan))
    return a.field_type === b.field_type &&
        a.resolution == b.resolution && a.pupil_resolution == b.pupil_resolution &&
        a.diameter_m == b.diameter_m && a.wavelength_um == b.wavelength_um &&
        a.schemas == b.schemas && isequal(a.pupil_grid, b.pupil_grid) &&
        a.output_quantity === b.output_quantity
end

# Admission uses topology and bindings at runtime. The prepared graph below
# still specializes execution on its concrete numerical owners.
Base.@nospecializeinfer function AOG._prepare_external_pupil_propagation(
        @nospecialize(owners::Tuple{Vararg{Union{OpticalTrainOwner,RuntimeOPDTrainOwner}}}),
        @nospecialize(branches::Tuple), @nospecialize(observations))
    count = length(owners)
    count >= 2 || return nothing
    graphs = Vector{AOG.PreparedAlgorithmGraph}(undef, count)
    trains = Vector{OpticalTrainOwner}(undef, count)
    paths = Vector{OpticalTrainPlan}(undef, count)
    for index in 1:count
        graph = getfield(branches, index)
        train = _scalar_train(getfield(owners, index))
        graphs[index] = graph
        trains[index] = train
        paths[index] = train.plan
    end
    reference = first(paths)
    all(plan -> _same_train_entrance(reference, plan), paths) || return nothing
    policies = map(AOG.graph_execution_policy, graphs)
    policy = first(policies)
    policy isa Union{AOG.StreamGraphExecution,AOG.CapturedGraphExecution} || return nothing
    all(other -> typeof(other) === typeof(policy), policies) || return nothing
    target = AOG.compute_device(first(graphs))
    all(graph -> AOG.compute_device(graph) == target, graphs) || return nothing
    # Admit only a scalar root and optional ordinary terminal pixel integration.
    # Exact input identity proves the terminal reads this root's raw product.
    configurations = Vector{NamedTuple}(undef, count)
    for index in 1:count
        configuration = _shared_path_configuration(graphs[index], trains[index])
        configuration === nothing && return nothing
        configurations[index] = configuration
    end
    # Independent graphs can encode an implicit ordering dependency through
    # caller-owned root inputs. Preserve their original chronology rather than
    # batching an input that a different path's raw or exported product changes.
    products = Tuple(output for (graph, train) in zip(graphs, trains)
        for output in (train.output, only(values(graph.outputs))))
    any(input -> any(output -> Base.mightalias(input, output), products),
        (input for graph in graphs for input in values(first(values(graph.nodes)).inputs))) && return nothing
    staged = Tuple(getproperty(first(values(graph.nodes)).inputs, role)
        for graph in graphs for role in (:pupil_opd,:pupil_amplitude))
    # Distinct overlapping native views can change an earlier path's pupil
    # while a later path is staged. Exact same-quantity sharing is safe; the
    # external-pupil contract already rejects cross-quantity aliases.
    for index in eachindex(staged), other in 1:index-1
        staged[index] === staged[other] && isodd(index) == isodd(other) && continue
        Base.mightalias(staged[index],staged[other]) && return nothing
    end
    runtime_inputs = (getproperty(first(values(graph.nodes)).inputs, role)
        for graph in graphs for role in keys(first(values(graph.nodes)).inputs)
        if role ∉ (:pupil_opd,:pupil_amplitude))
    any(input -> any(pupil -> Base.mightalias(input,pupil),staged),runtime_inputs) && return nothing
    prefix_count = 0
    for index in 1:minimum(plan -> length(plan.steps), paths)
        step = reference.steps[index]
        all(plan -> isequal(step, plan.steps[index]), paths) || break
        prefix_count = index
    end
    # Keep ordinary complete trajectories when there is no useful fork.
    0 < prefix_count < minimum(plan -> length(plan.steps), paths) || return nothing
    any(step -> step.op in (:propagate, :propagate_to_focus),
        reference.steps[1:prefix_count]) || return nothing
    inputs = Tuple(AOG.graph_input(_shared_port(index, role),
            :propagation => _shared_port(index, role), getproperty(node.inputs, role))
        for (index, graph) in enumerate(graphs)
        for node in (first(values(graph.nodes)),)
        for role in keys(node.inputs))
    outputs = Tuple(AOG.graph_output(_shared_output(index),
        configurations[index].pixels === nothing ? :propagation => _shared_output(index) :
            _shared_pixels(index) => :output) for index in eachindex(paths))
    plan = SharedOpticalTrainPlan(Tuple(paths), prefix_count)
    T = reference.field_type
    geometries = Vector{NamedTuple}(undef, count)
    for index in 1:count
        train = trains[index]
        geometries[index] = (; masks=train.workspace.masks, train.surfaces)
    end
    node = AOG.algorithm_node(:propagation, SharedOpticalTrainNode{T}, plan;
        props=(; geometries=Tuple(geometries)))
    pixels = Tuple(AOG.algorithm_node(_shared_pixels(index), AOG.PixelIntegrationNode{T},
        configurations[index].pixels) for index in eachindex(paths)
        if configurations[index].pixels !== nothing)
    links = Tuple(AOG.link(:propagation => _shared_output(index), _shared_pixels(index) => :input)
        for index in eachindex(paths) if configurations[index].pixels !== nothing)
    graph = AOG.prepare_algorithm_graph(AOG.algorithm_graph((node,pixels...);
        name=:shared_optical_prefix, inputs, outputs, links); target, execution=policy)
    bindings = Tuple(binding for index in eachindex(trains)
        for binding in (configurations[index].pixels === nothing ?
            ((AOG.graph_output(graph,_shared_output(index)),trains[index].output),) :
            ((getproperty(graph.nodes.propagation.outputs,_shared_output(index)),trains[index].output),
             (AOG.graph_output(graph,_shared_output(index)),only(values(graphs[index].outputs))))))
    publication = AOG._prepare_external_pupil_publication(graph, bindings)
    return (; graph, publication, state=AOG._ExternalPupilPropagationState(true))
end

function AOG.graph_node_ports(::Type{SharedOpticalTrainNode{T}}, plan::SharedOpticalTrainPlan) where {T}
    return Tuple(begin
            direction = AOG._port_direction(port)
            name = direction === :output ? _shared_output(index) :
                _shared_port(index, AOG._port_name(port))
            numeric_type = direction === :output ? _output_type(T, path.output_quantity) : T
            AOG.graph_port_contract(name, direction, AOG._port_role(port),
                numeric_type, port.format.shape, port.format.schema,
                port.format.layout)
        end for (index, path) in enumerate(plan.paths)
        for port in AOG.graph_node_ports(OpticalTrainNode{T}, path))
end

function _shared_train_inputs(inputs, index, plan, ::Type{T}) where {T}
    roles = Tuple(AOG._port_name(port) for port in AOG.graph_node_ports(OpticalTrainNode{T}, plan)
        if AOG._port_direction(port) === :input)
    return NamedTuple{roles}(map(role -> getproperty(inputs, _shared_port(index, role)), roles))
end

function _train_with_steps(plan::OpticalTrainPlan, steps)
    return OpticalTrainPlan(plan.field_type, steps, plan.resolution, plan.pupil_resolution,
        plan.diameter_m, plan.wavelength_um, plan.schemas, plan.pupil_grid,
        plan.output_quantity)
end

# Exact adopted Proper.WaveFront scalar geometry. Field/workspace identities
# belong to separate owners and must never be restored from a fork snapshot.
function _wavefront_geometry(wf)
    return (; wf.wavelength_m, wf.sampling_m, wf.z_m, wf.beam_diameter_m,
        wf.z_w0_m, wf.w0_m, wf.z_rayleigh_m, wf.current_fratio,
        wf.reference_surface, wf.beam_type_old, wf.propagator_type, wf.rayleigh_factor)
end

function _restore_wavefront_geometry!(wf, geometry::NamedTuple{names}) where {names}
    # Keep each name constant so Julia can assign the scalar and enum fields
    # without boxing the geometry or its individual values.
    ntuple(Val(length(names))) do i
        setproperty!(wf, names[i], getfield(geometry, i))
        return nothing
    end
    return nothing
end

# The prefix count is chosen during preparation. Reuse generic tuple slicing
# across train shapes and keep the resulting tuples concrete for execution.
Base.@nospecializeinfer function _shared_train_suffix(
        @nospecialize(owner::OpticalTrainOwner), prefix_count)
    return (; owner, steps=owner.plan.steps[prefix_count+1:end],
        masks=owner.workspace.masks[prefix_count+1:end])
end

Base.@nospecializeinfer function _shared_train_suffix(
        @nospecialize(owner::RuntimeOPDTrainOwner), prefix_count)
    return (; owner, steps=owner.train.plan.steps[prefix_count+1:end],
        masks=owner.train.workspace.masks[prefix_count+1:end],
        inputs=owner.inputs[prefix_count+1:end],
        interpolation=owner.interpolation[prefix_count+1:end])
end

function _enqueue_train_suffix!(branch, owner::OpticalTrainOwner, check::C) where {C}
    _step_train_optics!(owner.workspace, branch.steps, branch.masks, check)
    return nothing
end

function _enqueue_train_suffix!(branch, owner::RuntimeOPDTrainOwner, check::C) where {C}
    _step_mixed_train!(owner.train.workspace, branch.steps, branch.masks, check,
        branch.inputs, branch.interpolation)
    return nothing
end

# Branch construction is cold. Specialize the numerical owner on its own path,
# without inferring every other path while building this branch.
Base.@nospecializeinfer function _prepare_shared_branch(@nospecialize(path::OpticalTrainPlan),
        @nospecialize(geometry), index, @nospecialize(inputs::NamedTuple),
        @nospecialize(outputs::NamedTuple), target, prefix_count)
    path_inputs = _shared_train_inputs(inputs, index, path, path.field_type)
    output = getproperty(outputs, _shared_output(index))
    # This owner only resumes at the fork. The independent graph already
    # owns its complete train, including any fixed propagation cache.
    owner = _prepare_train_owner(path, path_inputs, (; output), target, geometry;
        whole_train=false)
    return _shared_train_suffix(owner, prefix_count)
end

Base.@nospecializeinfer function AOG.prepare_graph_node(::Type{SharedOpticalTrainNode{T}},
        @nospecialize(plan::SharedOpticalTrainPlan), @nospecialize(props::NamedTuple{(:geometries,)}),
        @nospecialize(inputs::NamedTuple), @nospecialize(outputs::NamedTuple),
        ::NamedTuple{()}, target) where {T}
    reference = first(plan.paths)
    prefix_plan = _train_with_steps(reference, reference.steps[1:plan.prefix_count])
    prefix_output = Backends.allocate_device_array(target, _output_type(T, reference.output_quantity),
        reference.resolution, reference.resolution)
    prefix_inputs = Tuple(_shared_train_inputs(inputs, index, prefix_plan, T)
        for index in eachindex(plan.paths))
    # The admitted graphs have already simulated these exact optical paths.
    # Reuse their static masks and geometry, keeping each owner's FFT scratch,
    # live field, input bindings and output buffers independent.
    base = first(props.geometries)
    prefix_geometry = (; masks=base.masks[1:plan.prefix_count],
        surfaces=view(base.surfaces, 1:(plan.prefix_count + 1)))
    geometry = last(prefix_geometry.surfaces)
    _require_output_reference(prefix_plan.output_quantity, geometry)
    prefix = _prepare_train_owner(prefix_plan, first(prefix_inputs),
        (; output=prefix_output), target, prefix_geometry)
    prefix_count = plan.prefix_count
    branches = Vector{NamedTuple}(undef, length(plan.paths))
    for index in eachindex(branches)
        branches[index] = _prepare_shared_branch(getfield(plan.paths, index),
            getfield(props.geometries, index), index, inputs, outputs, target, prefix_count)
    end
    validation = _prepare_shared_train_validation(target, prefix_inputs)
    return SharedOpticalTrainOwner(prefix, Tuple(branches), geometry, prefix_inputs, validation)
end

struct SharedTrainValidation{C,P,F}
    context::C
    runtime::P
    full::F
end

@kernel function _shared_train_equal!(flags, a, b, start)
    index = @index(Global, Linear)
    lane = @index(Local, Linear)
    block = @index(Group, Linear)
    mismatch = @localmem UInt32 (256,)
    mismatch[lane] = UInt32(index <= length(a) && a[index] != b[index])
    @synchronize
    for offset in (128,64,32,16,8,4,2,1)
        if lane <= offset
            mismatch[lane] |= mismatch[lane+offset]
        end
        @synchronize
    end
    if lane == 1
        flags[start+block] = UInt8(mismatch[1])
    end
end

_prepare_shared_train_validation(target, inputs) = Backends._prepare_device_execution_context(target)

function _prepare_shared_train_validation(
        target::Union{Backends.AcceleratorComputeDevice{Backends.CUDABackend},
            Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend}},
        inputs)
    reference = first(inputs)
    roles = (:pupil_opd, :pupil_amplitude)
    runtime = Tuple((getproperty(reference, role), getproperty(branch, role))
        for role in keys(reference) for branch in Base.tail(inputs) if role ∉ roles)
    pupil = Tuple((getproperty(reference, role), getproperty(branch, role))
        for role in roles for branch in Base.tail(inputs))
    full = (runtime..., pupil...)
    context = Backends._prepare_device_execution_context(target)
    # Leave unusual shapes on the portable comparison path.
    all(full) do (a,b)
        return !isempty(a) && axes(a) == axes(b) && !Base.has_offset_axes(a)
    end || return context
    return Backends._with_prepared_device_execution_context(context) do
        function capture(selected)
            isempty(selected) && return nothing
            counts = map(pair -> cld(length(first(pair)), 256), selected)
            device = Backends.allocate_device_array(target, UInt8, sum(counts))
            host = FixedSizeVector{UInt8,Vector{UInt8}}(undef, length(device))
            style = Backends.execution_style(device)
            function enqueue()
                start = 0
                for ((a,b), blocks) in zip(selected, counts)
                    Backends.launch_kernel_async!(style, _shared_train_equal!, device, a, b, start;
                        ndrange=256blocks)
                    start += blocks
                end
                return nothing
            end
            enqueue()
            Backends._synchronize_context!(context)
            graph = Backends._capture_prepared_device_kernel_graph(enqueue, context)
            # Acquire only the arrays read or written by this capture. The
            # runtime comparison never reads the freshly staged pupil planes.
            arrays = (device, Tuple(array for pair in selected for array in pair)...)
            return (; graph, arrays, device, host)
        end
        return SharedTrainValidation(context, capture(runtime), capture(full))
    end
end

function AOG._prepare_coordinated_frames(
        owner::SharedOpticalTrainOwner{P,B,G,I,<:SharedTrainValidation}, plant) where {P,B,G,I}
    return AOG._capture_external_frames(plant, owner.validation.runtime)
end

function AOG._shared_prefix_inputs_match(owner::SharedOpticalTrainOwner, include_pupil::Bool=true)
    return _shared_prefix_inputs_match(owner.validation, owner.inputs, include_pupil)
end

function _shared_prefix_inputs_match(context, inputs, include_pupil)
    return Backends._with_prepared_device_execution_context(context) do
        _shared_train_inputs_match(inputs, include_pupil)
    end
end

function _shared_prefix_inputs_match(validation::SharedTrainValidation, inputs, include_pupil)
    capture = include_pupil ? validation.full : validation.runtime
    return _shared_train_capture_matches(validation.context, capture)
end

_shared_train_capture_matches(context, ::Nothing) = true
function _shared_train_capture_matches(context, capture)
    Backends._with_prepared_device_execution_context(context) do
        Backends._launch_prepared_device_graph!(capture.graph, context, capture.arrays)
        Backends._copy_prepared_device_buffer!(context, parent(capture.host), capture.device)
        Backends._synchronize_context_blocking!(context)
    end
    return all(iszero, capture.host)
end

# Keep accelerator and other array providers on their bulk reduction. Julia's
# multi-array mapreduce materializes a temporary Bool array for dense CPU inputs.
_shared_train_equal(a, b) = mapreduce(==, &, a, b)
function _shared_train_equal(a::Array, b::Array)
    return all(i -> a[i] == b[i], eachindex(a, b))
end

# Match one role at a time with statically known field names. Indexing
# a large set of branch bindings by a runtime Symbol can box the whole tuple.
function _shared_branch_matches(reference, branch, include_pupil, roles::Tuple)
    isempty(roles) && return true
    role = first(roles)
    if include_pupil || role ∉ (:pupil_opd, :pupil_amplitude)
        _shared_train_equal(getproperty(reference, role), getproperty(branch, role)) ||
            return false
    end
    return _shared_branch_matches(reference, branch, include_pupil, Base.tail(roles))
end

function _shared_train_inputs_match(inputs, include_pupil)
    reference = first(inputs)
    for branch in Base.tail(inputs)
        _shared_branch_matches(reference, branch, include_pupil, keys(reference)) ||
            return false
    end
    return true
end

function _validate_shared_train_inputs!(owner)
    AOG._shared_prefix_inputs_match(owner) || throw(AOG.AlgorithmGraphError(
        "shared optical prefix requires equal runtime inputs in every branch"))
    return nothing
end

function _enqueue_shared_train!(owner)
    prefix = _scalar_train(owner.prefix)
    check = _train_checkpoint(prefix)
    # The prefix is a complete train. Only the suffix needs partial execution.
    _propagate_train_field!(owner.prefix, prefix.workspace.execution)
    return _enqueue_shared_branches!(owner.branches, prefix.workspace.wavefront.field,
        owner.geometry, check)
end

# Different suffixes can have different step and mask types. Keep the branch
# concrete and pass the fork geometry directly, without a captured closure.
function _enqueue_shared_branches!(branches::Tuple, source, geometry, check::C) where {C}
    isempty(branches) && return nothing
    branch = first(branches)
    train = _scalar_train(branch.owner)
    _restore_wavefront_geometry!(train.workspace.wavefront, geometry)
    Backends.copyto_backend_async!(train.workspace.wavefront.field, source)
    _enqueue_train_suffix!(branch, branch.owner, check)
    _finish_optical_train!(train.workspace.wavefront, train.output, train.finish)
    return _enqueue_shared_branches!(Base.tail(branches), source, geometry, check)
end

function AOG.step_graph_node!(owner::SharedOpticalTrainOwner)
    _validate_shared_train_inputs!(owner)
    return _enqueue_shared_train!(owner)
end

# The captured frame already contains the propagation node. On a stream the
# coordinator must still enqueue its optics before the downstream pixel nodes.
AOG._enqueue_matched_prefix!(::AOG._PreparedCapturedGraphExecution, nodes) = nothing
AOG._enqueue_matched_prefix!(::AOG._PreparedStreamGraphExecution, nodes) =
    _enqueue_shared_train!(nodes.propagation.owner)

AOG.enqueue_captured_graph_node!(owner::SharedOpticalTrainOwner) = _enqueue_shared_train!(owner)
AOG._preflight_captured_graph_node!(owner::SharedOpticalTrainOwner) = _validate_shared_train_inputs!(owner)
AOG.graph_node_capture_capability(owner::SharedOpticalTrainOwner) =
    _optical_train_capture_capability(Backends.compute_device(_scalar_train(owner.prefix).output))

function AOG.reset_graph_node!(owner::SharedOpticalTrainOwner)
    AOG.reset_graph_node!(owner.prefix)
    for branch in owner.branches
        AOG.reset_graph_node!(branch.owner)
    end
    return nothing
end
