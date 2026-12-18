# Runtime sampled OPD steps use the adopted Proper.prop_add_phase convention.
function _runtime_opd_step(step, ::Type{T}) where {T}
    fields = (:op, :name, :input, :size, :axes, :sampling_m, :center_pixel,
        :schema, :outside_opd_m)
    AOG._require_named_fields(step, fields, fields, "runtime OPD step")
    name = AOG._file_string(step.name, "runtime OPD name")
    input = AOG._file_identifier(step.input, "runtime OPD input")
    input in (:pupil_opd, :pupil_amplitude, :output, AOG._PROPER_CONFIG_FIELDS...) &&
        throw(AOG.AlgorithmGraphError("runtime OPD input '$input' is reserved"))
    grid = _sampled_grid(step, Float64, "runtime OPD")
    schema = AOG._file_string(step.schema, "runtime OPD schema")
    isempty(schema) && throw(AOG.AlgorithmGraphError("runtime OPD schema must not be empty"))
    outside_opd_m = T(AOG._file_real(step.outside_opd_m, "outside_opd_m"))
    isfinite(outside_opd_m) || throw(AOG.AlgorithmGraphError("outside_opd_m must be finite and representable"))
    return merge((; op=:add_opd, name, input), grid, (; schema, outside_opd_m))
end

function _sampled_grid(grid, ::Type{T}, context) where {T}
    dimensions = AOG._file_tuple(grid.size, "$context size")
    length(dimensions) == 2 || throw(AOG.AlgorithmGraphError("$context size requires two dimensions"))
    shape = map(dimensions) do dimension
        value = AOG._file_integer(dimension, "$context dimension")
        value > 0 || throw(AOG.AlgorithmGraphError("$context dimensions must be positive"))
        value
    end
    shape[1] <= typemax(Int) ÷ shape[2] ||
        throw(AOG.AlgorithmGraphError("$context shape is too large"))
    permutation = AOG._file_tuple(grid.axes, "$context axes")
    length(permutation) == 2 || throw(AOG.AlgorithmGraphError("$context axes requires two axes"))
    axes = map(x -> AOG._file_integer(x, "$context axis"), permutation)
    axes in ((1, 2), (2, 1)) ||
        throw(AOG.AlgorithmGraphError("$context axes must be [1,2] or [2,1]"))
    sampling_m = _mask_pair(grid.sampling_m, T, "$context sampling_m")
    all(>(zero(T)), sampling_m) || throw(AOG.AlgorithmGraphError("$context sampling_m must be positive"))
    center_pixel = _mask_pair(grid.center_pixel, T, "$context center_pixel")
    return (; size=shape, axes, sampling_m, center_pixel)
end

function _entrance_pupil_grid(config::NamedTuple, ::Type{T}, p) where {T}
    fields = (:size, :axes, :sampling_m, :center_pixel)
    AOG._require_named_fields(config, fields, fields, "pupil_grid")
    grid = _sampled_grid(config, T, "pupil_grid")
    grid.size == (p,p) || throw(AOG.AlgorithmGraphError("pupil_grid size must match the square entrance pupil ports"))
    return grid
end

_entrance_pupil_grid(config, ::Type, p) =
    throw(AOG.AlgorithmGraphError("pupil_grid must be a mapping"))

Base.@nospecializeinfer function _runtime_opd_indices(@nospecialize(steps::Tuple))
    inputs = Symbol[]
    indices = Int[]
    for index in eachindex(steps)
        step = getfield(steps, index)
        step.op === :add_opd || continue
        step.input in inputs && throw(AOG.AlgorithmGraphError("duplicate runtime OPD input '$(step.input)'"))
        push!(inputs, step.input)
        push!(indices, index)
    end
    return NamedTuple{Tuple(inputs)}(Tuple(indices))
end

function _runtime_opd_ports(::Type{T}, plan) where {T}
    return map(values(plan.opd_indices)) do index
        step = plan.steps[index]
        AOG.graph_port_contract(step.input, :input, :data, T,
            step.size, step.schema, :column_major)
    end
end

# Separable bilinear interpolation of real scalar samples. Index zero denotes an
# outside neighbor. Geometry contains no input/output or scratch bindings.
struct BilinearInterpolationPlan{I,W,A,T}
    row_indices::I
    column_indices::I
    row_weights::W
    column_weights::W
    axes::A
    outside::T
end
Adapt.@adapt_structure BilinearInterpolationPlan

function _grid_axis_map(n, source_size, sampling, source_sampling, center, ::Type{T}) where {T}
    indices = Vector{NTuple{2,Int}}(undef, n)
    weights = Vector{T}(undef, n)
    for index in 1:n
        coordinate = (index-fld(n,2)-1)*sampling/source_sampling+center
        isfinite(coordinate) || throw(AOG.AlgorithmGraphError("runtime OPD coordinate is not representable"))
        if 0 <= coordinate < source_size+1
            lower = floor(Int, coordinate)
            indices[index] = (1 <= lower <= source_size ? lower : 0,
                1 <= lower+1 <= source_size ? lower+1 : 0)
            weights[index] = coordinate-lower
        else
            indices[index] = (0, 0)
            weights[index] = zero(T)
        end
    end
    return FixedSizeVectorDefault{NTuple{2,Int}}(indices), FixedSizeVectorDefault{T}(weights)
end

function _bilinear_interpolation_plan(grid, n, sampling, outside::T) where {T}
    isfinite(sampling) && sampling > 0 || throw(AOG.AlgorithmGraphError("runtime OPD plane sampling must be finite and positive"))
    rows, dy = _grid_axis_map(n, grid.size[grid.axes[1]], sampling,
        grid.sampling_m[1], grid.center_pixel[1], T)
    columns, dx = _grid_axis_map(n, grid.size[grid.axes[2]], sampling,
        grid.sampling_m[2], grid.center_pixel[2], T)
    return BilinearInterpolationPlan(rows, columns, dy, dx, grid.axes, outside)
end

_prepare_grid_interpolation(::Nothing, target) = nothing
_prepare_grid_interpolation(plan::BilinearInterpolationPlan, ::Backends.HostComputeDevice) = plan

function _interpolation_device_array(source, target)
    destination = Backends.allocate_device_array(target, eltype(source), length(source))
    copyto!(destination, collect(source))
    return destination
end

function _prepare_grid_interpolation(plan::BilinearInterpolationPlan,
        target::Backends.AcceleratorComputeDevice{<:Union{Backends.CUDABackend,Backends.AMDGPUBackend}})
    return BilinearInterpolationPlan(_interpolation_device_array(plan.row_indices, target),
        _interpolation_device_array(plan.column_indices, target),
        _interpolation_device_array(plan.row_weights, target),
        _interpolation_device_array(plan.column_weights, target), plan.axes, plan.outside)
end

struct RuntimeOPDTrainOwner{O,P,I,G}
    train::O
    interpolation::P
    inputs::I
    entrance::G
end

_scalar_train(owner::RuntimeOPDTrainOwner) = owner.train

function AOG._prepare_with_reuse(previous::Union{OpticalTrainOwner,RuntimeOPDTrainOwner},
        ::Type{OpticalTrainNode{T}}, plan::OpticalTrainPlan{T}, ::NamedTuple{()},
        inputs::NamedTuple, outputs::NamedTuple{(:output,)}, ::NamedTuple{()}, target) where {T}
    train = _scalar_train(previous)
    # A plan holds private snapshots of sampled masks. Never infer equivalence
    # from dimensions or a node name when a prescription has been rebuilt.
    geometry = plan === train.plan ?
        (; masks=train.workspace.masks, surfaces=train.surfaces) : nothing
    return _prepare_train_owner(plan, inputs, outputs, target, geometry)
end

_require_sampled_train_target(::Backends.HostComputeDevice) = nothing
_require_sampled_train_target(::Backends.AcceleratorComputeDevice{<:Union{Backends.CUDABackend,Backends.AMDGPUBackend}}) = nothing
_require_sampled_train_target(target) =
    throw(AOG.AlgorithmGraphError("runtime OPD steps and pupil_grid support host, CUDA and AMDGPU compute devices only"))

Base.@nospecializeinfer function _prepare_runtime_opd_train(
        @nospecialize(plan::OpticalTrainPlan{T}), @nospecialize(inputs), @nospecialize(outputs),
        target, @nospecialize(geometry); whole_train=true) where {T}
    _require_sampled_train_target(target)
    length(plan.steps) <= AOG._PROPER_MAX_SAMPLED_STEPS ||
        throw(AOG.AlgorithmGraphError("sampled scalar train exceeds the total optical step limit"))
    keys(inputs) == (:pupil_opd, :pupil_amplitude, keys(plan.opd_indices)...) ||
        throw(AOG.AlgorithmGraphError("runtime OPD input roles do not match the train"))
    for index in values(plan.opd_indices)
        step = getfield(plan.steps, index)
        array = getproperty(inputs, step.input)
        eltype(array) === T && size(array) == step.size &&
            !Base.has_offset_axes(array) && Backends.compute_device(array) == target ||
            throw(AOG.AlgorithmGraphError("runtime OPD buffer contract mismatch for '$(step.input)'"))
    end
    train = _prepare_optical_train(plan, inputs, outputs, target, geometry; whole_train)
    # Sample each OPD on its incident plane, before that optical step is applied.
    interpolation = Vector{Union{Nothing,BilinearInterpolationPlan}}(nothing, length(plan.steps))
    opd_inputs = Vector{Union{Nothing,AbstractMatrix}}(nothing, length(plan.steps))
    for index in values(plan.opd_indices)
        step = getfield(plan.steps, index)
        sampling = train.surfaces[index].sampling_m
        grid = _bilinear_interpolation_plan(step, plan.resolution, sampling, step.outside_opd_m)
        interpolation[index] = _prepare_grid_interpolation(grid, target)
        opd_inputs[index] = getproperty(inputs, step.input)
    end
    entrance_geometry = plan.pupil_grid === nothing ? nothing :
        _bilinear_interpolation_plan(plan.pupil_grid, plan.resolution,
            plan.diameter_m/plan.pupil_resolution, zero(T))
    entrance = _prepare_grid_interpolation(entrance_geometry, target)
    return RuntimeOPDTrainOwner(train, Tuple(interpolation), Tuple(opd_inputs), entrance)
end

@inline function _grid_sample(input, row, column, permutation, outside)
    (iszero(row) || iszero(column)) && return outside
    return permutation[1] == 1 ? input[row, column] : input[column, row]
end

@inline function _interpolated_sample(input, row, column, plan::BilinearInterpolationPlan)
    i, j = plan.row_indices[row], plan.column_indices[column]
    dy, dx = plan.row_weights[row], plan.column_weights[column]
    permutation, outside = plan.axes, plan.outside
    return (1-dy)*((1-dx)*_grid_sample(input, i[1], j[1], permutation, outside)+
        dx*_grid_sample(input, i[1], j[2], permutation, outside))+
        dy*((1-dx)*_grid_sample(input, i[2], j[1], permutation, outside)+
        dx*_grid_sample(input, i[2], j[2], permutation, outside))
end

function _interpolate_grid!(output, input, plan::BilinearInterpolationPlan)
    _interpolate_grid!(Backends.execution_style(output), output, input, plan)
    return nothing
end

function _interpolate_grid!(::Backends.ScalarCPUStyle, output, input, plan::BilinearInterpolationPlan)
    for column in axes(output, 2), row in axes(output, 1)
        output[row,column] = _interpolated_sample(input, row, column, plan)
    end
    return nothing
end

Backends.KernelAbstractions.@kernel function _interpolate_grid_kernel!(output, input, plan)
    row, column = Backends.KernelAbstractions.@index(Global, NTuple)
    if row <= size(output, 1) && column <= size(output, 2)
        output[row,column] = _interpolated_sample(input, row, column, plan)
    end
end

function _interpolate_grid!(style::Backends.AcceleratorStyle, output, input,
        plan::BilinearInterpolationPlan)
    Backends.launch_kernel_async!(style, _interpolate_grid_kernel!, output, input, plan;
        ndrange=size(output))
    return nothing
end

# Keep the index literal for each heterogeneous surface, including a
# shared train suffix. Both callers bound generation to 256 steps.
@generated function _step_mixed_train!(workspace, steps::S, masks::M, check::C,
        inputs::I, interpolation::P) where {S<:Tuple,M<:Tuple,C,I,P}
    calls = map(1:fieldcount(S)) do i
        input = I === Nothing ? nothing : :(inputs[$i])
        plan = P === Nothing ? nothing : :(interpolation[$i])
        return quote
            _check_propagation(check)
            _step_opd_optic!(workspace, $input, steps[$i], masks[$i], $plan)
        end
    end
    return quote
        $(calls...)
        nothing
    end
end

function _step_opd_optic!(workspace, input, step, mask, ::Nothing,phase=nothing)
    _train_optic!(workspace.wavefront, step, mask, workspace.context)
    return nothing
end

function _step_opd_optic!(workspace, input, step, mask, interpolation::BilinearInterpolationPlan,phase=nothing)
    _interpolate_grid!(workspace.padded_opd, input, interpolation)
    Proper._apply_phase!(workspace.wavefront, workspace.padded_opd, phase)
    return nothing
end

function _propagate_train_field!(owner::RuntimeOPDTrainOwner, execution::Union{Nothing,PupilExecution},
        check::C=_train_checkpoint(owner)) where {C}
    train = owner.train
    _begin_optical_train!(owner)
    workspace = train.workspace
    _step_mixed_train!(workspace, train.plan.steps, _train_optics(workspace, execution), check,
        owner.inputs, owner.interpolation)
    return nothing
end

AOG.step_graph_node!(owner::RuntimeOPDTrainOwner) =
    _step_train_execution!(owner,owner.train.workspace.execution)

_begin_optical_train!(owner::RuntimeOPDTrainOwner, phase=nothing) =
    _begin_sampled_pupil!(owner.train, owner.entrance, phase)

_begin_sampled_pupil!(train, ::Nothing, phase=nothing) = _begin_optical_train!(train, phase)

function _begin_sampled_pupil!(train, entrance::BilinearInterpolationPlan, phase=nothing)
    workspace = train.workspace
    if _fuse_grid_interpolation(Backends.execution_style(workspace.wavefront.field))
        return _begin_device_entrance!(train, phase, _interpolated_sample, entrance)
    end
    _interpolate_grid!(workspace.padded_opd, train.pupil_opd, entrance)
    _interpolate_grid!(workspace.padded_amplitude, train.pupil_amplitude, entrance)
    return _form_entrance_field!(train, phase)
end

AOG.optical_sampling_m(owner::RuntimeOPDTrainOwner) = AOG.optical_sampling_m(owner.train)
AOG.optical_sampling_requires_step(::RuntimeOPDTrainOwner) = false
AOG.graph_node_capture_capability(owner::RuntimeOPDTrainOwner) =
    _optical_train_capture_capability(Backends.compute_device(owner.train.output))
AOG.reset_graph_node!(owner::RuntimeOPDTrainOwner) = AOG.reset_graph_node!(owner.train)
