"""
    TemporalMirrorConfig

Cold configuration of an opt-in CPU mirror graph node. The graph advances
one `frame_period_s` per step. The requested command is held for
`ticks_per_frame` equal drive intervals. All calibration arrays refer to
physical command order, including for a sparsely occupied actuator grid.
"""
struct TemporalMirrorConfig{C,O}
    spatial::C
    frame_period_s::Float64
    ticks_per_frame::Int
    options::O
end

struct _TemporalMirrorNode{N} end

"""
    mirror_tick_node(node)

Return a temporal mirror node definition for one drive tick per graph step.
Preserve the original tick duration, calibration, name and ports. A scheduler
must hold the input through the original number of ticks and publish only
completed ticks. This creates no shared runtime state.
"""
function mirror_tick_node(node::AlgorithmNodeDefinition{Name,_TemporalMirrorNode{N}}) where {Name,N}
    c = node.config
    tick = TemporalMirrorConfig(c.spatial, c.frame_period_s / c.ticks_per_frame, 1, c.options)
    return algorithm_node(Name, _TemporalMirrorNode{N}, tick; props=node.props)
end

struct _TemporalMirrorOwner{S,R}
    spatial::S
    response::R
    ticks::Int
end

graph_node_ports(::Type{_TemporalMirrorNode{N}}, config::TemporalMirrorConfig) where {N} =
    graph_node_ports(N, config.spatial)

# Inactive grid positions must remain zero even with a biased stroke curve.
# The spatial owner already validated and inverted the physical index map.
_grid_parameter(v::Real, indices) = v
_grid_parameter(v::AbstractVector, indices) = [i == 0 ? zero(eltype(v)) : v[i] for i in indices]
_grid_stroke(::Nothing, indices) = nothing
function _grid_stroke(stroke, indices)
    x, y = stroke.commands, stroke.coefficients
    values = zeros(eltype(y), length(x), length(indices))
    for (j, i) in enumerate(indices)
        i == 0 && continue
        copyto!(view(values, :, j), view(y, :, size(y, 2) == 1 ? 1 : i))
    end
    return (; commands=x, coefficients=values)
end

_mirror_options(::_DeformableMirrorSurfaceOwner, options) = options
function _mirror_options(owner::_GridGaussianMirrorOwner, options)
    indices = owner.command_indices
    stroke = _grid_stroke(options.stroke, indices)
    settling_modes = map(options.settling_modes) do term
        merge(term, (; shape=_grid_parameter(term.shape, indices)))
    end
    creep = map(options.creep) do term
        merge(term, (; fraction=_grid_parameter(term.fraction, indices)))
    end
    thermal = map(options.thermal) do term
        merge(term, (; power_weights=_grid_parameter(term.power_weights, indices)))
    end
    return merge(options, (; stroke, settling_modes, creep, thermal))
end

function prepare_graph_node(::Type{_TemporalMirrorNode{N}}, config::TemporalMirrorConfig,
        props, inputs::NamedTuple, outputs::NamedTuple, parameters::NamedTuple, target) where {N}
    target isa HostComputeDevice || throw(AlgorithmGraphError(
        "temporal mirror response requires CPU execution"))
    spatial = prepare_graph_node(N, config.spatial, props, inputs, outputs, parameters, target)
    options = _mirror_options(spatial, config.options)
    response = Optics.prepare_dm_response(spatial.deformable_mirror;
        sample_period_s=config.frame_period_s / config.ticks_per_frame, options...)
    return _TemporalMirrorOwner(spatial, response, config.ticks_per_frame)
end

_load_mirror_drive!(s::_DeformableMirrorSurfaceOwner) =
    set_command!(s.deformable_mirror, s.pdm_command)
function _load_mirror_drive!(s::_GridGaussianMirrorOwner)
    grid = command_storage(s.deformable_mirror)
    return _fill_grid_dm_command!(ScalarCPUStyle(), grid, s.pdm_command,
        s.command_indices, launch_kernel!)
end

function step_graph_node!(owner::_TemporalMirrorOwner)
    _load_mirror_drive!(owner.spatial)
    opd = Optics.advance_response!(owner.response, owner.ticks)
    copyto!(owner.spatial.output, opd)
    return nothing
end

graph_node_capture_capability(::_TemporalMirrorOwner) = GraphNodeCaptureUnsupported()

function reset_graph_node!(owner::_TemporalMirrorOwner)
    Optics.reset_response!(owner.response)
    fill!(owner.spatial.output, 0)
    return nothing
end

const _MirrorFileFactory = Union{typeof(_deformable_mirror_surface_f32_node),
    typeof(_gaussian_deformable_mirror_surface_f32_node),
    typeof(_grid_gaussian_deformable_mirror_surface_f32_node)}

# Strings in the response name construction roles, never file paths. The
# usual node bindings mapping supplies external names and resolves aliases.
function _mirror_roles!(roles, value::AbstractString)
    push!(roles, _file_identifier(value, "temporal mirror binding"))
end
function _mirror_roles!(roles, values::Union{Tuple,NamedTuple})
    for (key, value) in pairs(values)
        # Model and motion names are literals, including on settling modes.
        key in (:gas, :gas_geometry) || _mirror_roles!(roles, value)
    end
end
_mirror_roles!(roles, value) = nothing
function _mirror_roles(config)
    roles = Symbol[]
    spec = config.temporal_response
    spec isa NamedTuple || throw(_file_error("temporal mirror", "expected a table"))
    _mirror_roles!(roles, spec)
    return Tuple(unique!(roles))
end
function graph_node_bindings(::_MirrorFileFactory, config::NamedTuple)
    haskey(config, :temporal_response) || return ()
    return map(_mirror_roles(config)) do role
        haskey(config, role) || throw(_file_error("temporal mirror", "missing binding '$role'"))
        _file_identifier(getproperty(config, role), "temporal mirror binding")
    end
end

function _mirror_array(value, config, bindings, label)
    role = _file_identifier(value, label)
    array = _require_binding(bindings, getproperty(config, role), label)
    array isa AbstractArray{<:Real} && !(eltype(array) <: Bool) &&
        execution_style(array) isa ScalarCPUStyle ||
        throw(_file_error(label, "expected a real CPU array"))
    Base.require_one_based_indexing(array)
    all(isfinite, array) || throw(_file_error(label, "nonfinite calibration"))
    return array
end

function _mirror_vector(value, config, bindings, n, label)
    if value isa Real
        return Float64(_file_real(value, label))
    end
    v = _mirror_array(value, config, bindings, label)
    size(v) == (n,) || throw(_file_error(label, "expected one value per physical actuator"))
    return FixedSizeVectorDefault(Vector{Float64}(v))
end

function _mirror_stroke(spec, config, bindings, n)
    label = "temporal mirror stroke"
    fields = (:commands, :coefficients)
    spec isa NamedTuple || throw(_file_error(label, "expected a table"))
    _require_named_fields(spec, fields, fields, label)
    x = collect(Float64, _file_real_tuple(spec.commands, label))
    y = spec.coefficients isa Tuple ?
        reshape(collect(Float64, _file_real_tuple(spec.coefficients, label)), :, 1) :
        _mirror_array(spec.coefficients, config, bindings, label)
    ndims(y) == 2 && size(y, 1) == length(x) && size(y, 2) in (1, n) ||
        throw(_file_error(label, "expected knots × (1 or physical actuators)"))
    return (; commands=FixedSizeVectorDefault(x),
        coefficients=FixedSizeMatrixDefault(Matrix{Float64}(y)))
end

_mirror_terms(term::NamedTuple) = (term,)
_mirror_terms(terms::Tuple) = terms
_mirror_terms(value) = throw(_file_error("temporal mirror", "expected a table or array of tables"))
function _mirror_time(term, fields, label)
    term isa NamedTuple || throw(_file_error(label, "expected a table"))
    _require_named_fields(term, fields, fields, label)
    return _file_real(term.time_constant_s, label)
end

function _mirror_geometry(spec, label)
    geometry = get(spec, :gas_geometry, nothing)
    isnothing(geometry) && return nothing
    geometry isa NamedTuple || throw(_file_error(label, "expected gas geometry table"))
    haskey(geometry, :motion) || return geometry
    geometry.motion in ("piston", "tilt") ||
        throw(_file_error(label, "expected piston or tilt motion"))
    return merge(geometry, (; motion=Symbol(geometry.motion)))
end

function _mirror_options(spec, config, bindings, n)
    label = "temporal mirror response"
    number(key) = haskey(spec, key) ? _file_real(getproperty(spec, key), label) : nothing
    shaping = _file_real_tuple(get(spec, :shaping, (1.0,)), label)
    stroke = haskey(spec, :stroke) ? _mirror_stroke(spec.stroke, config, bindings, n) : nothing
    gas = get(spec, :gas, nothing)
    if haskey(spec, :gas)
        models = ("kinetic", "squeeze_film", "reynolds", "reynolds_edge")
        gas isa NamedTuple && get(gas, :model, nothing) in models ||
            throw(_file_error(label, "expected a gas model from $models"))
        gas = merge(gas, (; model=Symbol(gas.model)))
    end
    gas_geometry = _mirror_geometry(spec, label)
    settling_modes = map(_mirror_terms(get(spec, :settling_modes, ()))) do term
        fields = (:shape, :natural_frequency_hz, :damping_ratio)
        term isa NamedTuple || throw(_file_error(label, "expected a settling mode table"))
        _require_named_fields(term, (fields..., :gas_geometry), fields, label)
        term.shape isa AbstractString || throw(_file_error(label, "expected a shape binding"))
        shape = _mirror_vector(term.shape, config, bindings, n, "settling mode shape")
        (; shape, natural_frequency_hz=_file_real(term.natural_frequency_hz, label),
            damping_ratio=_file_real(term.damping_ratio, label),
            gas_geometry=_mirror_geometry(term, label))
    end
    creep = map(_mirror_terms(get(spec, :creep, ()))) do term
        t = _mirror_time(term, (:time_constant_s, :fraction), "mirror creep")
        fraction = _mirror_vector(term.fraction, config, bindings, n, "creep fraction")
        (; time_constant_s=t, fraction)
    end
    thermal = map(_mirror_terms(get(spec, :thermal, ()))) do term
        fields = (:time_constant_s, :power_weights, :opd_per_power)
        t = _mirror_time(term, fields, "mirror thermal mode")
        w = _mirror_vector(term.power_weights, config, bindings, n, "power weights")
        power_weights = w isa Real ? FixedSizeVectorDefault(fill(w, n)) : w
        opd = _mirror_array(term.opd_per_power, config, bindings, "thermal OPD pattern")
        ndims(opd) == 2 || throw(_file_error(label, "expected a 2D OPD map"))
        (; time_constant_s=t, power_weights,
            opd_per_power=FixedSizeMatrixDefault(Matrix{Float64}(opd)))
    end
    return (; shaping, stroke, settling_modes, gas, gas_geometry, creep, thermal,
        natural_frequency_hz=number(:natural_frequency_hz),
        damping_ratio=number(:damping_ratio))
end

function _mirror_file_node(factory, name, config, props, bindings)
    haskey(config, :temporal_response) || return factory(name, config, props)
    spec = config.temporal_response
    label = "node '$name' temporal_response"
    spec isa NamedTuple || throw(_file_error(label, "expected a table"))
    fields = (:frame_period_s, :ticks_per_frame, :shaping, :stroke, :settling_modes, :creep, :thermal,
        :natural_frequency_hz, :damping_ratio, :gas, :gas_geometry)
    _require_named_fields(spec, fields, (:frame_period_s,), label)
    period = Float64(_file_real(spec.frame_period_s, label))
    ticks = _file_integer(get(spec, :ticks_per_frame, 1), label)
    isfinite(period) && period > 0 && ticks > 0 ||
        throw(_file_error(label, "expected positive frame period and tick count"))
    spatial = Base.structdiff(config, NamedTuple{(:temporal_response, _mirror_roles(config)...)})
    node = factory(name, spatial, props)
    options = _mirror_options(spec, config, bindings, node.config.actuator_count)
    return algorithm_node(name, _TemporalMirrorNode{_node_type(node)},
        TemporalMirrorConfig(node.config, period, ticks, options))
end

_deformable_mirror_surface_f32_node(name, config, props, bindings) =
    _mirror_file_node(_deformable_mirror_surface_f32_node, name, config, props, bindings)
_gaussian_deformable_mirror_surface_f32_node(name, config, props, bindings) =
    _mirror_file_node(_gaussian_deformable_mirror_surface_f32_node, name, config, props, bindings)
_grid_gaussian_deformable_mirror_surface_f32_node(name, config, props, bindings) =
    _mirror_file_node(_grid_gaussian_deformable_mirror_surface_f32_node, name, config, props, bindings)
