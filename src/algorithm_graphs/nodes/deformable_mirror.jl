struct DeformableMirrorSurfaceNode{T<:AbstractFloat} end

"""Construction values for one measured deformable-mirror surface node."""
struct DeformableMirrorSurfaceNodeConfig{TD,AM}
    telescope::TD
    actuator_count::Int
    actuator_model::AM
    pdm_command_schema::String
    surface_opd_schema::String
    actuator_coordinates_schema::String
    influence_functions_schema::String
end

function _deformable_mirror_surface_config(
    ::Type{T};
    resolution::Integer,
    telescope_diameter_m::Real,
    central_obstruction_ratio::Real,
    pupil_reflectivity::Real,
    aperture_revision::Integer,
    actuator_count::Integer,
    actuator_model,
    pdm_command_schema::AbstractString,
    surface_opd_schema::AbstractString,
    actuator_coordinates_schema::AbstractString,
    influence_functions_schema::AbstractString,
) where {T<:AbstractFloat}
    count = Int(actuator_count)
    count > 0 || throw(AlgorithmGraphError(
        "deformable-mirror actuator_count must be greater than zero",
    ))
    schemas = (
        pdm_command_schema,
        surface_opd_schema,
        actuator_coordinates_schema,
        influence_functions_schema,
    )
    all(schema -> !isempty(schema), schemas) || throw(AlgorithmGraphError(
        "deformable-mirror scientific schemas must not be empty",
    ))
    telescope = try
        TelescopeDefinition(
            resolution=Int(resolution),
            diameter=telescope_diameter_m,
            central_obstruction=central_obstruction_ratio,
            pupil_reflectivity=pupil_reflectivity,
            revision=Int(aperture_revision),
            T=T,
        )
    catch error
        error isa AbstractAdaptiveOpticsSimError || rethrow()
        throw(AlgorithmGraphError(sprint(showerror, error)))
    end
    return DeformableMirrorSurfaceNodeConfig(
        telescope,
        count,
        actuator_model,
        String(pdm_command_schema),
        String(surface_opd_schema),
        String(actuator_coordinates_schema),
        String(influence_functions_schema),
    )
end

"""
    deformable_mirror_surface_node(name; resolution, telescope_diameter_m,
                                   actuator_count, pdm_command_schema,
                                   surface_opd_schema,
                                   actuator_coordinates_schema,
                                   influence_functions_schema, ...)

Declare one complete-command physical deformable-mirror operation. The graph
supplies sampled actuator coordinates and calibrated influence functions as
startup sparse parameters. Each step applies the complete PDM command through
the native [`DeformableMirror`](@ref) implementation and publishes one complete
surface OPD. No actuator layout or influence width is inferred.

The default actuator response is the native linear static response. Direct
Julia construction may supply an explicit native `actuator_model`; the
maintained YAML factory deliberately keeps that choice out of configuration
until a typed file representation is defined.
"""
function deformable_mirror_surface_node(
    name::Symbol;
    resolution::Integer,
    telescope_diameter_m::Real,
    actuator_count::Integer,
    pdm_command_schema::AbstractString,
    surface_opd_schema::AbstractString,
    actuator_coordinates_schema::AbstractString,
    influence_functions_schema::AbstractString,
    central_obstruction_ratio::Real=0,
    pupil_reflectivity::Real=1,
    aperture_revision::Integer=0,
    actuator_model=nothing,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _deformable_mirror_surface_config(
        T;
        resolution,
        telescope_diameter_m,
        central_obstruction_ratio,
        pupil_reflectivity,
        aperture_revision,
        actuator_count,
        actuator_model,
        pdm_command_schema,
        surface_opd_schema,
        actuator_coordinates_schema,
        influence_functions_schema,
    )
    return algorithm_node(
        name,
        DeformableMirrorSurfaceNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{DeformableMirrorSurfaceNode{T}},
    config::DeformableMirrorSurfaceNodeConfig,
) where {T}
    resolution = config.telescope.resolution
    return (
        graph_port_contract(
            :pdm_command,
            :input,
            :data,
            T,
            (config.actuator_count,),
            config.pdm_command_schema,
            :column_major,
        ),
        graph_port_contract(
            :surface_opd,
            :output,
            :data,
            T,
            (resolution, resolution),
            config.surface_opd_schema,
            :column_major,
        ),
        graph_port_contract(
            :actuator_coordinates,
            :input,
            :parameter,
            T,
            (2, config.actuator_count),
            config.actuator_coordinates_schema,
            :column_major,
        ),
        graph_port_contract(
            :influence_functions,
            :input,
            :parameter,
            T,
            (resolution * resolution, config.actuator_count),
            config.influence_functions_schema,
            :column_major,
        ),
    )
end

struct _DeformableMirrorSurfaceOwner{DM,Command,Output,Multiplication}
    deformable_mirror::DM
    pdm_command::Command
    output::Output
    multiplication::Multiplication
end

@inline _prepare_dm_surface_multiply(dm, ::GaussianInfluenceOperator) = nothing
@inline _prepare_dm_surface_multiply(dm, modes) =
    _prepare_mul_coefficients(dm.state.opd_vec)

@kernel function _count_nonfinite_graph_values_kernel!(count, values, n::Int)
    index = @index(Global, Linear)
    if index <= n && !isfinite(@inbounds(values[index]))
        @inbounds KernelAbstractions.@atomic count[1] = UInt32(1)
    end
end

function _require_finite_graph_values(
    ::ScalarCPUStyle,
    values::AbstractArray,
    role::AbstractString,
)
    all(isfinite, values) || throw(AlgorithmGraphError("$role must be finite"))
    return nothing
end

function _require_finite_graph_values(
    style::AcceleratorStyle,
    values::AbstractArray,
    role::AbstractString,
)
    nonfinite_count = similar(values, UInt32, 1)
    fill!(nonfinite_count, UInt32(0))
    launch_kernel!(
        style,
        _count_nonfinite_graph_values_kernel!,
        nonfinite_count,
        values,
        length(values);
        ndrange=length(values),
    )
    host_count = Vector{UInt32}(undef, 1)
    copyto!(host_count, nonfinite_count)
    iszero(only(host_count)) || throw(AlgorithmGraphError(
        "$role must be finite",
    ))
    return nothing
end

@inline function _require_finite_graph_values(
    values::AbstractArray,
    role::AbstractString,
)
    return _require_finite_graph_values(execution_style(values), values, role)
end

function prepare_graph_node(
    ::Type{DeformableMirrorSurfaceNode{T}},
    config::DeformableMirrorSurfaceNodeConfig,
    ::NamedTuple{()},
    inputs::NamedTuple{(:pdm_command,)},
    outputs::NamedTuple{(:surface_opd,)},
    parameters::NamedTuple{(:actuator_coordinates,:influence_functions)},
    target,
) where {T}
    actuator_coordinates = Array(parameters.actuator_coordinates)
    all(isfinite, actuator_coordinates) || throw(AlgorithmGraphError(
        "deformable-mirror actuator coordinates must be finite",
    ))
    _require_finite_graph_values(
        parameters.influence_functions,
        "deformable-mirror influence functions",
    )
    topology = SampledActuatorTopology(actuator_coordinates; T=T)
    metadata = (schema=config.influence_functions_schema,)
    influence_model = MeasuredInfluenceFunctions{
        T,
        typeof(parameters.influence_functions),
        typeof(metadata),
    }(
        parameters.influence_functions,
        metadata,
    )
    telescope = prepare_telescope(config.telescope, target)
    deformable_mirror = DeformableMirror(
        telescope;
        topology,
        influence_model,
        actuator_model=config.actuator_model,
        T=T,
        backend=compute_device_backend(target),
    )
    return _DeformableMirrorSurfaceOwner(
        deformable_mirror,
        inputs.pdm_command,
        outputs.surface_opd,
        _prepare_dm_surface_multiply(deformable_mirror, deformable_mirror.state.modes),
    )
end

@inline function step_graph_node!(owner::_DeformableMirrorSurfaceOwner)
    set_command!(owner.deformable_mirror, owner.pdm_command)
    update_surface!(owner.deformable_mirror)
    copyto!(owner.output, surface_opd(owner.deformable_mirror))
    return nothing
end

@inline function enqueue_graph_node!(owner::_DeformableMirrorSurfaceOwner)
    copyto_backend_async!(
        command_storage(owner.deformable_mirror),
        owner.pdm_command,
    )
    _update_dm_surface_async!(owner.deformable_mirror, owner.multiplication)
    copyto_backend_async!(
        owner.output,
        surface_opd(owner.deformable_mirror),
    )
    return nothing
end

@inline function _coordinate_gaussian_capture_capability(
    ::GaussianInfluenceOperator,
    ::LinearStaticActuators,
    ::AcceleratorStyle,
)
    return GraphNodeCaptureSafe()
end

@inline function _coordinate_gaussian_capture_capability(
    influence,
    actuator_response,
    style,
)
    return GraphNodeCaptureUnsupported()
end

# These static actuator stages enqueue only fixed-buffer device broadcasts.
# Stateful or custom stages require a separate capture qualification.
@inline _static_dm_actuators_capture_safe(::AbstractDMActuatorModel) = false
@inline _static_dm_actuators_capture_safe(::LinearStaticActuators) = true
@inline _static_dm_actuators_capture_safe(::ClippedActuators) = true
@inline _static_dm_actuators_capture_safe(::ActuatorHealthMap) = true
@inline _static_dm_stages_capture_safe(::Tuple{}) = true
@inline function _static_dm_stages_capture_safe(stages::Tuple)
    return _static_dm_actuators_capture_safe(first(stages)) &&
        _static_dm_stages_capture_safe(Base.tail(stages))
end
@inline _static_dm_actuators_capture_safe(model::CompositeDMActuatorModel) =
    _static_dm_stages_capture_safe(model.stages)

@inline function _dm_surface_capture_capability(
    ::Union{DenseInfluenceMatrix,MeasuredInfluenceFunctions},
    modes,
    actuator_response,
    ::AcceleratorStyle,
)
    # Preparation snapshots these two influence families into a dense matrix
    # on the selected device. Their hot path is a fixed-buffer device mul!.
    return _static_dm_actuators_capture_safe(actuator_response) ?
        GraphNodeCaptureSafe() : GraphNodeCaptureUnsupported()
end

@inline _dm_surface_capture_capability(model, modes, actuator_response, style) =
    _coordinate_gaussian_capture_capability(modes, actuator_response, style)

@inline function graph_node_capture_capability(
    owner::_DeformableMirrorSurfaceOwner,
)
    deformable_mirror = owner.deformable_mirror
    return _dm_surface_capture_capability(
        influence_model(deformable_mirror),
        deformable_mirror.state.modes,
        actuator_model(deformable_mirror),
        execution_style(owner.output),
    )
end

@inline function reset_graph_node!(owner::_DeformableMirrorSurfaceOwner)
    fill!(surface_opd(owner.deformable_mirror), zero(eltype(owner.output)))
    fill!(owner.output, zero(eltype(owner.output)))
    return nothing
end

struct GaussianDeformableMirrorSurfaceNode{T<:AbstractFloat} end

"""Construction values for one analytic Gaussian deformable-mirror node."""
struct GaussianDeformableMirrorSurfaceNodeConfig{TD,T,AM}
    telescope::TD
    actuator_count::Int
    influence_width::T
    actuator_model::AM
    pdm_command_schema::String
    surface_opd_schema::String
    actuator_coordinates_schema::String
end

function _gaussian_deformable_mirror_surface_config(
    ::Type{T};
    resolution::Integer,
    telescope_diameter_m::Real,
    central_obstruction_ratio::Real,
    pupil_reflectivity::Real,
    aperture_revision::Integer,
    actuator_count::Integer,
    influence_width::Real,
    actuator_model,
    pdm_command_schema::AbstractString,
    surface_opd_schema::AbstractString,
    actuator_coordinates_schema::AbstractString,
) where {T<:AbstractFloat}
    count = Int(actuator_count)
    count > 0 || throw(AlgorithmGraphError(
        "Gaussian deformable-mirror actuator_count must be greater than zero",
    ))
    width = T(influence_width)
    isfinite(width) && width > zero(T) || throw(AlgorithmGraphError(
        "Gaussian deformable-mirror influence_width must be finite and " *
        "greater than zero",
    ))
    schemas = (
        pdm_command_schema,
        surface_opd_schema,
        actuator_coordinates_schema,
    )
    all(schema -> !isempty(schema), schemas) || throw(AlgorithmGraphError(
        "Gaussian deformable-mirror scientific schemas must not be empty",
    ))
    telescope = try
        TelescopeDefinition(
            resolution=Int(resolution),
            diameter=telescope_diameter_m,
            central_obstruction=central_obstruction_ratio,
            pupil_reflectivity=pupil_reflectivity,
            revision=Int(aperture_revision),
            T=T,
        )
    catch error
        error isa AbstractAdaptiveOpticsSimError || rethrow()
        throw(AlgorithmGraphError(sprint(showerror, error)))
    end
    return GaussianDeformableMirrorSurfaceNodeConfig(
        telescope,
        count,
        width,
        actuator_model,
        String(pdm_command_schema),
        String(surface_opd_schema),
        String(actuator_coordinates_schema),
    )
end

"""
    gaussian_deformable_mirror_surface_node(name; resolution,
        telescope_diameter_m, actuator_count, influence_width,
        pdm_command_schema, surface_opd_schema,
        actuator_coordinates_schema, ...)

Declare one complete-command analytic Gaussian deformable-mirror operation.
The graph snapshots caller-supplied actuator coordinates in normalized pupil
coordinates and evaluates the native matrix-free Gaussian influence model.
`influence_width` uses the same normalized-pupil coordinate system.

Each PDM command element is the unit-peak surface-OPD coefficient, in metres,
of its actuator's Gaussian influence function. The total output superposes all
actuator contributions and is also surface OPD in metres. A normalized hardware
command requires an explicit, separately qualified command-calibration adapter.
Use [`deformable_mirror_surface_node`](@ref) when sampled measured influence
functions are available.
"""
function gaussian_deformable_mirror_surface_node(
    name::Symbol;
    resolution::Integer,
    telescope_diameter_m::Real,
    actuator_count::Integer,
    influence_width::Real,
    pdm_command_schema::AbstractString,
    surface_opd_schema::AbstractString,
    actuator_coordinates_schema::AbstractString,
    central_obstruction_ratio::Real=0,
    pupil_reflectivity::Real=1,
    aperture_revision::Integer=0,
    actuator_model=nothing,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _gaussian_deformable_mirror_surface_config(
        T;
        resolution,
        telescope_diameter_m,
        central_obstruction_ratio,
        pupil_reflectivity,
        aperture_revision,
        actuator_count,
        influence_width,
        actuator_model,
        pdm_command_schema,
        surface_opd_schema,
        actuator_coordinates_schema,
    )
    return algorithm_node(
        name,
        GaussianDeformableMirrorSurfaceNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{GaussianDeformableMirrorSurfaceNode{T}},
    config::GaussianDeformableMirrorSurfaceNodeConfig,
) where {T}
    resolution = config.telescope.resolution
    return (
        graph_port_contract(
            :pdm_command,
            :input,
            :data,
            T,
            (config.actuator_count,),
            config.pdm_command_schema,
            :column_major,
        ),
        graph_port_contract(
            :surface_opd,
            :output,
            :data,
            T,
            (resolution, resolution),
            config.surface_opd_schema,
            :column_major,
        ),
        graph_port_contract(
            :actuator_coordinates,
            :input,
            :parameter,
            T,
            (2, config.actuator_count),
            config.actuator_coordinates_schema,
            :column_major,
        ),
    )
end

function prepare_graph_node(
    ::Type{GaussianDeformableMirrorSurfaceNode{T}},
    config::GaussianDeformableMirrorSurfaceNodeConfig,
    ::NamedTuple{()},
    inputs::NamedTuple{(:pdm_command,)},
    outputs::NamedTuple{(:surface_opd,)},
    parameters::NamedTuple{(:actuator_coordinates,)},
    target,
) where {T}
    actuator_coordinates = Array(parameters.actuator_coordinates)
    all(isfinite, actuator_coordinates) || throw(AlgorithmGraphError(
        "Gaussian deformable-mirror actuator coordinates must be finite",
    ))
    metadata = (
        schema=config.actuator_coordinates_schema,
        coordinate_system=NormalizedPupilCoordinates(),
    )
    topology = SampledActuatorTopology(
        actuator_coordinates;
        metadata,
        T=T,
    )
    telescope = prepare_telescope(config.telescope, target)
    deformable_mirror = DeformableMirror(
        telescope;
        topology,
        influence_model=GaussianInfluenceWidth(config.influence_width),
        actuator_model=config.actuator_model,
        T=T,
        backend=compute_device_backend(target),
    )
    return _DeformableMirrorSurfaceOwner(
        deformable_mirror,
        inputs.pdm_command,
        outputs.surface_opd,
        _prepare_dm_surface_multiply(deformable_mirror, deformable_mirror.state.modes),
    )
end

struct GridGaussianDeformableMirrorSurfaceNode{T<:AbstractFloat} end

"""Construction values for one separable regular-grid Gaussian DM node."""
struct GridGaussianDeformableMirrorSurfaceNodeConfig{TD,T<:AbstractFloat}
    telescope::TD
    actuator_count::Int
    actuator_axis_count::Int
    actuator_pitch::T
    influence_width::T
    pdm_command_schema::String
    surface_opd_schema::String
    actuator_grid_indices_schema::String
end

function _grid_gaussian_deformable_mirror_surface_config(
    ::Type{T};
    resolution::Integer,
    telescope_diameter_m::Real,
    central_obstruction_ratio::Real,
    pupil_reflectivity::Real,
    aperture_revision::Integer,
    actuator_count::Integer,
    actuator_axis_count::Integer,
    actuator_pitch::Real,
    influence_width::Real,
    pdm_command_schema::AbstractString,
    surface_opd_schema::AbstractString,
    actuator_grid_indices_schema::AbstractString,
) where {T<:AbstractFloat}
    actuator_count isa Bool && throw(AlgorithmGraphError(
        "grid Gaussian deformable-mirror actuator_count must be an " *
        "integer, not Bool",
    ))
    0 < actuator_count <= typemax(Int) || throw(AlgorithmGraphError(
        "grid Gaussian deformable-mirror actuator_count must be positive " *
        "and fit the host index range",
    ))
    count = Int(actuator_count)
    actuator_axis_count isa Bool && throw(AlgorithmGraphError(
        "grid Gaussian deformable-mirror actuator_axis_count must be an " *
        "integer, not Bool",
    ))
    1 < actuator_axis_count <= isqrt(typemax(Int32)) || throw(
        AlgorithmGraphError(
            "grid Gaussian deformable-mirror actuator_axis_count must be " *
            "greater than one and its square must fit Int32",
        ),
    )
    axis_count = Int(actuator_axis_count)
    count <= axis_count * axis_count || throw(AlgorithmGraphError(
        "grid Gaussian deformable-mirror actuator_count must not exceed " *
        "actuator_axis_count squared",
    ))
    actuator_pitch isa Bool && throw(AlgorithmGraphError(
        "grid Gaussian deformable-mirror actuator_pitch must be a real " *
        "value, not Bool",
    ))
    pitch = T(actuator_pitch)
    isfinite(pitch) && pitch > zero(T) || throw(AlgorithmGraphError(
        "grid Gaussian deformable-mirror actuator_pitch must be finite " *
        "and greater than zero",
    ))
    width = T(influence_width)
    isfinite(width) && width > zero(T) || throw(AlgorithmGraphError(
        "grid Gaussian deformable-mirror influence_width must be finite " *
        "and greater than zero",
    ))
    schemas = (
        pdm_command_schema,
        surface_opd_schema,
        actuator_grid_indices_schema,
    )
    all(schema -> !isempty(schema), schemas) || throw(AlgorithmGraphError(
        "grid Gaussian deformable-mirror scientific schemas must not be " *
        "empty",
    ))
    telescope = try
        TelescopeDefinition(
            resolution=Int(resolution),
            diameter=telescope_diameter_m,
            central_obstruction=central_obstruction_ratio,
            pupil_reflectivity=pupil_reflectivity,
            revision=Int(aperture_revision),
            T=T,
        )
    catch error
        error isa AbstractAdaptiveOpticsSimError || rethrow()
        throw(AlgorithmGraphError(sprint(showerror, error)))
    end
    return GridGaussianDeformableMirrorSurfaceNodeConfig(
        telescope,
        count,
        axis_count,
        pitch,
        width,
        String(pdm_command_schema),
        String(surface_opd_schema),
        String(actuator_grid_indices_schema),
    )
end

"""
    grid_gaussian_deformable_mirror_surface_node(name; resolution,
        telescope_diameter_m, actuator_count, actuator_axis_count,
        actuator_pitch, influence_width, pdm_command_schema,
        surface_opd_schema, actuator_grid_indices_schema, ...)

Declare an analytic Gaussian deformable-mirror operation whose active
actuators occupy a subset of a square regular grid. The startup
`actuator_grid_indices` parameter maps each complete PDM command element to
one column-major cell of that grid.

The prepared node scatters the active command into a zero-filled grid and
evaluates the Gaussian surface as `X * C * Y'`. This factorization is
mathematically equivalent to summing the declared Gaussian influence function
at every mapped actuator coordinate. It is not valid for an irregular grid or
for a registration that breaks separability.
"""
function grid_gaussian_deformable_mirror_surface_node(
    name::Symbol;
    resolution::Integer,
    telescope_diameter_m::Real,
    actuator_count::Integer,
    actuator_axis_count::Integer,
    actuator_pitch::Real,
    influence_width::Real,
    pdm_command_schema::AbstractString,
    surface_opd_schema::AbstractString,
    actuator_grid_indices_schema::AbstractString,
    central_obstruction_ratio::Real=0,
    pupil_reflectivity::Real=1,
    aperture_revision::Integer=0,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _grid_gaussian_deformable_mirror_surface_config(
        T;
        resolution,
        telescope_diameter_m,
        central_obstruction_ratio,
        pupil_reflectivity,
        aperture_revision,
        actuator_count,
        actuator_axis_count,
        actuator_pitch,
        influence_width,
        pdm_command_schema,
        surface_opd_schema,
        actuator_grid_indices_schema,
    )
    return algorithm_node(
        name,
        GridGaussianDeformableMirrorSurfaceNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{GridGaussianDeformableMirrorSurfaceNode{T}},
    config::GridGaussianDeformableMirrorSurfaceNodeConfig,
) where {T}
    resolution = config.telescope.resolution
    return (
        graph_port_contract(
            :pdm_command,
            :input,
            :data,
            T,
            (config.actuator_count,),
            config.pdm_command_schema,
            :column_major,
        ),
        graph_port_contract(
            :surface_opd,
            :output,
            :data,
            T,
            (resolution, resolution),
            config.surface_opd_schema,
            :column_major,
        ),
        graph_port_contract(
            :actuator_grid_indices,
            :input,
            :parameter,
            Int32,
            (config.actuator_count,),
            config.actuator_grid_indices_schema,
            :column_major,
        ),
    )
end

struct _GridGaussianDeformableMirrorSurfaceOwner{
    DM,
    Command,
    Indices,
    Output,
}
    deformable_mirror::DM
    pdm_command::Command
    command_indices::Indices
    output::Output
end

@inline function _grid_dm_command(active_command, index)
    return iszero(index) ? zero(eltype(active_command)) : @inbounds(active_command[index])
end

@kernel function _fill_grid_dm_command_kernel!(grid, active_command, command_indices)
    i = @index(Global, Linear)
    @inbounds grid[i] = _grid_dm_command(active_command, command_indices[i])
end

@inline function _fill_grid_dm_command!(::ScalarCPUStyle, grid, active_command, command_indices, launch)
    @inbounds for i in eachindex(grid, command_indices)
        grid[i] = _grid_dm_command(active_command, command_indices[i])
    end
    return grid
end

@inline function _fill_grid_dm_command!(style::AcceleratorStyle, grid, active_command, command_indices, launch)
    launch(style, _fill_grid_dm_command_kernel!, grid, active_command, command_indices;
        ndrange=length(grid))
    return grid
end

function prepare_graph_node(
    ::Type{GridGaussianDeformableMirrorSurfaceNode{T}},
    config::GridGaussianDeformableMirrorSurfaceNodeConfig,
    ::NamedTuple{()},
    inputs::NamedTuple{(:pdm_command,)},
    outputs::NamedTuple{(:surface_opd,)},
    parameters::NamedTuple{(:actuator_grid_indices,)},
    target,
) where {T}
    grid_indices_host = Int32.(Array(parameters.actuator_grid_indices))
    grid_extent = config.actuator_axis_count * config.actuator_axis_count
    all(index -> 1 <= index <= grid_extent, grid_indices_host) || throw(
        AlgorithmGraphError(
            "grid Gaussian deformable-mirror actuator_grid_indices must " *
            "address the declared actuator grid",
        ),
    )
    length(unique(grid_indices_host)) == config.actuator_count || throw(
        AlgorithmGraphError(
            "grid Gaussian deformable-mirror actuator_grid_indices must " *
            "be unique",
        ),
    )
    # Invert the fixed actuator map once. Zero marks an inactive location,
    # so one pass writes both active commands and the gaps in the grid.
    command_indices_host = zeros(Int32, grid_extent)
    for (index, location) in enumerate(grid_indices_host)
        command_indices_host[location] = index
    end
    command_indices = similar(inputs.pdm_command, Int32, grid_extent)
    copyto!(command_indices, command_indices_host)
    topology = ActuatorGridTopology(
        config.actuator_axis_count;
        actuator_pitch=config.actuator_pitch,
        T=T,
    )
    telescope = prepare_telescope(config.telescope, target)
    deformable_mirror = DeformableMirror(
        telescope;
        topology,
        influence_model=GaussianInfluenceWidth(config.influence_width),
        T=T,
        backend=compute_device_backend(target),
    )
    return _GridGaussianDeformableMirrorSurfaceOwner(
        deformable_mirror,
        inputs.pdm_command,
        command_indices,
        outputs.surface_opd,
    )
end

@inline function step_graph_node!(
    owner::_GridGaussianDeformableMirrorSurfaceOwner,
)
    grid_command = command_storage(owner.deformable_mirror)
    _fill_grid_dm_command!(execution_style(grid_command), grid_command,
        owner.pdm_command, owner.command_indices, launch_kernel!)
    update_surface!(owner.deformable_mirror)
    copyto!(owner.output, surface_opd(owner.deformable_mirror))
    return nothing
end

@inline function enqueue_graph_node!(
    owner::_GridGaussianDeformableMirrorSurfaceOwner,
)
    grid_command = command_storage(owner.deformable_mirror)
    _fill_grid_dm_command!(execution_style(grid_command), grid_command,
        owner.pdm_command, owner.command_indices, launch_kernel_async!)
    _update_dm_surface_async!(owner.deformable_mirror)
    copyto_backend_async!(
        owner.output,
        surface_opd(owner.deformable_mirror),
    )
    return nothing
end

@inline graph_node_capture_capability(
    ::_GridGaussianDeformableMirrorSurfaceOwner,
) = GraphNodeCaptureSafe()

@inline function reset_graph_node!(
    owner::_GridGaussianDeformableMirrorSurfaceOwner,
)
    fill!(
        command_storage(owner.deformable_mirror),
        zero(eltype(owner.pdm_command)),
    )
    fill!(
        surface_opd(owner.deformable_mirror),
        zero(eltype(owner.output)),
    )
    fill!(owner.output, zero(eltype(owner.output)))
    return nothing
end
