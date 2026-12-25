"""
Graph adapter for a multilayer atmosphere producing a pupil optical path difference
map.
"""
struct MultiLayerAtmosphereOPDNode{T<:AbstractFloat} end

"""Construction values for one finite multilayer atmosphere OPD node."""
struct MultiLayerAtmosphereOPDNodeConfig{TD,AD,S,T<:AbstractFloat}
    telescope::TD
    atmosphere::AD
    source::S
    atmosphere_step::T
    sample_at::Symbol
    rng_seed::UInt64
    atmosphere_opd_schema::String
    amplitude_schema::String
    padding::Int
end

function _multilayer_atmosphere_opd_config(
    ::Type{T};
    resolution::Integer,
    telescope_diameter_m::Real,
    central_obstruction_ratio::Real=0,
    pupil_reflectivity::Real=1,
    aperture_revision::Integer=0,
    r0::Real,
    reference_wavelength_m::Real,
    L0::Real=25,
    low_frequency_completion::Bool=false,
    fractional_cn2,
    wind_speed,
    wind_direction_deg,
    altitude,
    layer_ids,
    atmosphere_step::Real,
    sample_at::Symbol=:endpoint,
    rng_seed::Integer,
    atmosphere_opd_schema::AbstractString,
    propagation::Symbol=:geometric,
    source_wavelength_m::Union{Nothing,Real}=nothing,
    amplitude_schema::AbstractString="",
    padding::Union{Nothing,Integer}=nothing,
    source_separation_arcsec::Real=0,
    source_position_angle_deg::Real=0,
) where {T<:AbstractFloat}
    atmosphere_step isa Bool && throw(AlgorithmGraphError(
        "atmosphere_step must be a real duration, not Bool",
    ))
    step = T(atmosphere_step)
    isfinite(step) && step > zero(T) || throw(AlgorithmGraphError(
        "atmosphere_step must be finite and positive",
    ))
    sample_at in (:endpoint, :midpoint) || throw(AlgorithmGraphError(
        "sample_at must be :endpoint or :midpoint",
    ))
    rng_seed isa Bool && throw(AlgorithmGraphError(
        "multilayer atmosphere rng_seed must be an integer, not Bool",
    ))
    rng_seed >= 0 || throw(AlgorithmGraphError(
        "multilayer atmosphere rng_seed must be nonnegative",
    ))
    rng_seed <= typemax(UInt64) || throw(AlgorithmGraphError(
        "multilayer atmosphere rng_seed exceeds UInt64",
    ))
    isempty(atmosphere_opd_schema) && throw(AlgorithmGraphError(
        "multilayer atmosphere OPD schema must not be empty",
    ))

    if propagation === :fresnel
        padding = something(padding, 2)
        !isempty(amplitude_schema) && amplitude_schema != atmosphere_opd_schema ||
            throw(AlgorithmGraphError("Fresnel propagation requires a distinct amplitude_schema"))
        !isnothing(source_wavelength_m) && !(source_wavelength_m isa Bool) &&
            isfinite(T(source_wavelength_m)) && T(source_wavelength_m) > zero(T) ||
            throw(AlgorithmGraphError("Fresnel propagation requires a positive source_wavelength_m"))
        !(padding isa Bool) && padding > 0 ||
            throw(AlgorithmGraphError("Fresnel padding must be a positive integer"))
    elseif propagation !== :geometric
        throw(AlgorithmGraphError("atmosphere propagation must be geometric or fresnel"))
    elseif !isempty(amplitude_schema) || !isnothing(source_wavelength_m) || !isnothing(padding)
        throw(AlgorithmGraphError("amplitude_schema, source_wavelength_m and padding require Fresnel propagation"))
    end
    telescope, atmosphere, source = try
        telescope = TelescopeDefinition(
            resolution=resolution,
            diameter=telescope_diameter_m,
            central_obstruction=central_obstruction_ratio,
            pupil_reflectivity=pupil_reflectivity,
            revision=aperture_revision,
            T=T,
        )
        atmosphere = MultiLayerAtmosphereDefinition(
            r0=r0,
            reference_wavelength_m=reference_wavelength_m,
            L0=L0,
            low_frequency_completion=low_frequency_completion,
            fractional_cn2=fractional_cn2,
            wind_speed=wind_speed,
            wind_direction_deg=wind_direction_deg,
            altitude=altitude,
            layer_ids=layer_ids,
            T=T,
        )
        geometry = (; separation_arcsec=source_separation_arcsec,
            position_angle_deg=source_position_angle_deg, T)
        source = propagation === :geometric ? Source(; geometry...) :
            Source(; geometry..., band=:custom, wavelength=source_wavelength_m,
                photon_irradiance=one(T))
        (telescope, atmosphere, source)
    catch error
        error isa AbstractAdaptiveOpticsSimError || rethrow()
        throw(AlgorithmGraphError(sprint(showerror, error)))
    end
    return MultiLayerAtmosphereOPDNodeConfig(
        telescope,
        atmosphere,
        source,
        step,
        sample_at,
        UInt64(rng_seed),
        String(atmosphere_opd_schema),
        String(amplitude_schema),
        Int(something(padding, 1)),
    )
end

"""
    multilayer_atmosphere_opd_node(name; resolution,
        telescope_diameter_m, r0, reference_wavelength_m, fractional_cn2, wind_speed,
        wind_direction_deg, altitude, layer_ids, atmosphere_step,
        rng_seed, atmosphere_opd_schema, sample_at=:endpoint, ...)

Declare one finite moving-screen multilayer-atmosphere operation. Preparation
creates the stochastic phase screens and one infinite-source direction renderer
on the graph's exact compute device. `source_separation_arcsec` and
`source_position_angle_deg` select the atmospheric line of sight, using the same
polar convention as the optical source (default: on axis). Each invocation
advances the single atmosphere writer by `atmosphere_step` seconds and publishes one
complete pupil-plane atmospheric OPD map in metres. Set `low_frequency_completion=true`
to advect an additional long-period screen with each layer.

For a step covering [t, t + Δt), the default `sample_at=:endpoint` renders
the screen at t + Δt. Set `sample_at=:midpoint` for t + Δt/2. Both advance
the model clock by Δt. For example, five midpoint samples over a 10 ms
exposure use `atmosphere_step=0.002` and a matching 2 ms source period.

Set `propagation=:fresnel`, `source_wavelength_m`, and `amplitude_schema` to
publish a wavelength-specific OPD and the matching `atmosphere_amplitude`
including telescope transmission. Connect both to the sensor at this
wavelength. `padding` extends the periodic propagation grid by an integer
factor at fixed pitch (default 2 for Fresnel). The default
`:geometric` publishes OPD only.

The node owns its evolving atmosphere and RNG state. It does not infer cadence
from a detector exposure or wall time, apply a deformable-mirror surface, or
retain historical atmosphere epochs.
"""
function multilayer_atmosphere_opd_node(
    name::Symbol;
    resolution::Integer,
    telescope_diameter_m::Real,
    r0::Real,
    reference_wavelength_m::Real,
    fractional_cn2,
    wind_speed,
    wind_direction_deg,
    altitude,
    layer_ids,
    atmosphere_step::Real,
    sample_at::Symbol=:endpoint,
    rng_seed::Integer,
    atmosphere_opd_schema::AbstractString,
    propagation::Symbol=:geometric,
    source_wavelength_m::Union{Nothing,Real}=nothing,
    amplitude_schema::AbstractString="",
    padding::Union{Nothing,Integer}=nothing,
    L0::Real=25,
    low_frequency_completion::Bool=false,
    central_obstruction_ratio::Real=0,
    pupil_reflectivity::Real=1,
    aperture_revision::Integer=0,
    source_separation_arcsec::Real=0,
    source_position_angle_deg::Real=0,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _multilayer_atmosphere_opd_config(
        T;
        resolution,
        telescope_diameter_m,
        central_obstruction_ratio,
        pupil_reflectivity,
        aperture_revision,
        r0,
        reference_wavelength_m,
        L0,
        low_frequency_completion,
        fractional_cn2,
        wind_speed,
        wind_direction_deg,
        altitude,
        layer_ids,
        atmosphere_step,
        sample_at,
        rng_seed,
        atmosphere_opd_schema,
        propagation, source_wavelength_m, amplitude_schema, padding,
        source_separation_arcsec,
        source_position_angle_deg,
    )
    return algorithm_node(
        name,
        MultiLayerAtmosphereOPDNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{MultiLayerAtmosphereOPDNode{T}},
    config::MultiLayerAtmosphereOPDNodeConfig,
) where {T}
    resolution = config.telescope.resolution
    dims = (resolution, resolution)
    opd = graph_port_contract(:atmosphere_opd, :output, :data, T, dims,
        config.atmosphere_opd_schema, :column_major)
    isempty(config.amplitude_schema) && return (opd,)
    amplitude = graph_port_contract(:atmosphere_amplitude, :output, :data, T,
        dims, config.amplitude_schema, :column_major)
    return (opd, amplitude)
end

mutable struct _MultiLayerAtmosphereOPDOwner{
    D,
    TEL,
    TARGET,
    A,
    R,
    P,
    RNG,
    REPLAY,
    REJECTION,
    L,
    T<:AbstractFloat,
}
    definition::D
    telescope::TEL
    target::TARGET
    atmosphere::A
    renderer::R
    pupil::P
    rng::RNG
    replay::REPLAY
    rejection::REJECTION
    layered::L
    atmosphere_step::T
    rng_seed::UInt64
end

function prepare_graph_node(
    ::Type{MultiLayerAtmosphereOPDNode{T}},
    config::MultiLayerAtmosphereOPDNodeConfig,
    ::NamedTuple{()},
    ::NamedTuple{()},
    outputs::NamedTuple,
    ::NamedTuple{()},
    target,
) where {T}
    amplitude = isempty(config.amplitude_schema) ? nothing : outputs.atmosphere_amplitude
    return _prepare_multilayer_atmosphere_opd(config, outputs.atmosphere_opd,
        target, nothing, amplitude)
end

# Frozen flow samples the screen at x + shift − v(t + Δt). Adding vΔt/2
# to the footprint samples the midpoint without changing the clock, the
# screen state or the number of propagations. Captured replay copies the
# renderer geometry below. Streamed Fresnel uses the padded layer contexts.
function _center_screen_samples!(renderer, layered, layers, step)
    for (i, layer) in enumerate(layers)
        p = layer.params
        dx = (p.wind_velocity_x * step / p.sampling_m) / 2
        dy = (p.wind_velocity_y * step / p.sampling_m) / 2
        renderer.shift_x[i] += dx
        renderer.shift_y[i] += dy
        if _has_drift(layered)
            ctx = layered.contexts[i]
            layered.contexts[i] = Atmospheres.LayerRenderContext(
                ctx.shift_x + dx, ctx.shift_y + dy, ctx.footprint_scale)
        end
    end
    return nothing
end

function _prepare_multilayer_atmosphere_opd(config::MultiLayerAtmosphereOPDNodeConfig,
        output, target, rejection, amplitude=nothing)
    T = eltype(output)
    telescope = prepare_telescope(config.telescope, target)
    atmosphere = prepare_timed_atmosphere(
        config.atmosphere,
        telescope,
        target,
    )
    renderer = prepare_atmosphere_renderer(atmosphere, telescope, config.source)
    pupil = PupilFunction(telescope, output)
    rng = Backends._prepare_counter_rng(target, config.rng_seed)
    advance_by!(atmosphere, zero(T), rng)
    prepared_rejection = _prepare_spatial_ao_rejection(rejection, atmosphere)
    _apply_spatial_ao_rejection!(prepared_rejection)
    layered = _prepare_layered_pupil(config, atmosphere, pupil, amplitude)
    if config.sample_at === :midpoint
        _center_screen_samples!(renderer, layered, atmosphere.layers, config.atmosphere_step)
    end
    replay = _prepare_moving_screen_replay(
        atmosphere,
        renderer,
        config.atmosphere_step;
        resolution=_has_drift(layered) ? size(layered.wave.values, 1) : size(output, 1),
        separate_layers=_has_drift(layered),
    )
    return _MultiLayerAtmosphereOPDOwner(
        config.atmosphere,
        telescope,
        target,
        atmosphere,
        renderer,
        pupil,
        rng,
        replay,
        prepared_rejection,
        layered,
        config.atmosphere_step,
        config.rng_seed,
    )
end

@inline function step_graph_node!(owner::_MultiLayerAtmosphereOPDOwner)
    enqueue_graph_node!(owner)
    Backends.synchronize_backend!(execution_style(owner.pupil.opd))
    return nothing
end

@inline function enqueue_graph_node!(owner::_MultiLayerAtmosphereOPDOwner)
    epoch = advance_by!(owner.atmosphere, owner.atmosphere_step, owner.rng)
    return _enqueue_atmosphere!(owner.target, owner, epoch)
end

@inline function _enqueue_atmosphere!(::AbstractComputeDevice, owner, epoch)
    if _has_drift(owner.layered)
        _enqueue_layered_pupil!(owner, (owner.atmosphere, owner.layered.contexts))
    else
        _render_atmosphere_async!(owner.pupil, owner.renderer, owner.atmosphere, epoch)
        _publish_static_aperture!(owner.layered, owner.pupil)
    end
    return nothing
end

# Compute the native and coarse sampling origins on the same device in both
# policies. Host rounding before subtracting the scaled displacement can move
# a Float32 origin by one ulp. Streamed execution advances the host clock above,
# while capture advances it on completion. Advance the device offsets just once.
@inline _enqueue_atmosphere!(::AcceleratorComputeDevice, owner, epoch) =
    _enqueue_atmosphere_replay!(owner)

@inline enqueue_captured_graph_node!(owner::_MultiLayerAtmosphereOPDOwner) =
    _enqueue_atmosphere_replay!(owner)

@inline function _enqueue_atmosphere_replay!(owner)
    if _has_drift(owner.layered)
        Atmospheres._enqueue_screen_motion!(execution_style(owner.pupil.opd), owner.replay)
        _enqueue_layered_pupil!(owner, owner.replay)
    else
        _enqueue_moving_screen_replay!(owner.pupil.opd, owner.renderer, owner.replay)
        _publish_static_aperture!(owner.layered, owner.pupil)
    end
    return nothing
end

@inline function _preflight_captured_graph_node!(
    owner::_MultiLayerAtmosphereOPDOwner,
)
    _preflight_atmosphere_replay_step(
        owner.atmosphere,
        owner.atmosphere_step,
    )
    return nothing
end

@inline function _complete_captured_graph_node!(
    owner::_MultiLayerAtmosphereOPDOwner,
)
    advance_by!(
        owner.atmosphere,
        owner.atmosphere_step,
        owner.rng,
    )
    return nothing
end

@inline graph_node_capture_capability(
    owner::_MultiLayerAtmosphereOPDOwner,
) = _multilayer_atmosphere_capture_capability(owner.target)

@inline _multilayer_atmosphere_capture_capability(
    ::AcceleratorComputeDevice,
) = GraphNodeCaptureSafe()

@inline _multilayer_atmosphere_capture_capability(
    ::AbstractComputeDevice,
) = GraphNodeCaptureUnsupported()

function reset_graph_node!(owner::_MultiLayerAtmosphereOPDOwner)
    _reset_graph_rng!(owner.rng, owner.rng_seed)
    _reset_multilayer_atmosphere!(owner.atmosphere, owner.rng)
    _apply_spatial_ao_rejection!(owner.rejection)
    _reset_moving_screen_replay!(owner.replay)
    fill!(owner.pupil.opd, zero(eltype(owner.pupil.opd)))
    isnothing(owner.layered) || fill!(owner.layered.amplitude, zero(eltype(owner.pupil.opd)))
    return nothing
end

"""Apply the spatial adaptive-optics residual model to a sampled wavefront."""
struct SpatialAOResidualNode{T<:AbstractFloat} end

"""Cold finite-atmosphere definition and explicit idealized spatial rejection."""
struct SpatialAOResidualNodeConfig{A,R}
    atmosphere::A
    rejection::R
end

"""
    spatial_ao_residual_node(name; rejection::SpatialAORejection,
        residual_opd_schema, T=Float32, atmosphere_keywords...)

Declare an idealized facility-AO residual in metres, independent of any downstream
DM. Atmosphere keywords are those of `multilayer_atmosphere_opd_node`, except
`atmosphere_opd_schema`. The sole output is `residual_opd` on native [x,y] axes.

Full periodic layer screens are filtered once after initialization and after
reset, before pupil extraction. Each step advances by `atmosphere_step` using
the existing atmosphere RNG/timeline and captured replay; it performs no FFT,
additional random draw, or RMS normalization. This model supplies no facility
calibration, WFS noise, temporal servo, or additional command compensation.
"""
function spatial_ao_residual_node(name::Symbol; rejection::SpatialAORejection,
        residual_opd_schema::AbstractString, T::Type{<:AbstractFloat}=Float32,
        atmosphere_keywords...)
    haskey(atmosphere_keywords, :atmosphere_opd_schema) && throw(AlgorithmGraphError(
        "spatial AO residual uses residual_opd_schema, not atmosphere_opd_schema"))
    config = _multilayer_atmosphere_opd_config(T;
        atmosphere_opd_schema=residual_opd_schema, atmosphere_keywords...)
    isempty(config.amplitude_schema) || throw(AlgorithmGraphError("spatial AO residual requires geometric propagation"))
    return algorithm_node(name, SpatialAOResidualNode{T},
        SpatialAOResidualNodeConfig(config, rejection); props=NamedTuple())
end

function graph_node_ports(::Type{SpatialAOResidualNode{T}},
        config::SpatialAOResidualNodeConfig) where {T}
    atmosphere = config.atmosphere
    n = atmosphere.telescope.resolution
    return (graph_port_contract(:residual_opd, :output, :data, T, (n, n),
        atmosphere.atmosphere_opd_schema, :column_major),)
end

function prepare_graph_node(::Type{SpatialAOResidualNode{T}},
        config::SpatialAOResidualNodeConfig, ::NamedTuple{()}, ::NamedTuple{()},
        outputs::NamedTuple{(:residual_opd,)}, ::NamedTuple{()}, target) where {T}
    return _prepare_multilayer_atmosphere_opd(config.atmosphere,
        outputs.residual_opd, target, config.rejection)
end
