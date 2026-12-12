"""Internal model trait for atmosphere-coupled complex-field propagation."""
abstract type AbstractAtmosphericFieldModel end

"""Internal zero-size strategy for atmosphere-field synchronization behavior."""
abstract type AbstractAtmosphericFieldExecutionStrategy end

struct GeometricFieldSynchronousStrategy <: AbstractAtmosphericFieldExecutionStrategy end
struct GeometricFieldAsyncStrategy <: AbstractAtmosphericFieldExecutionStrategy end
struct LayeredFresnelFieldSynchronousStrategy <: AbstractAtmosphericFieldExecutionStrategy end
struct LayeredFresnelFieldAsyncStrategy <: AbstractAtmosphericFieldExecutionStrategy end

struct GeometricAtmosphericPropagation{T<:AbstractFloat} <: AbstractAtmosphericFieldModel
    chromatic_reference_wavelength::Union{Nothing,T}
end

"""
Propagate an incident plane wave through descending phase screens to the
receiving pupil. The telescope transmission and pupil OPD are applied at
the receiver. Padding extends the sampled atmosphere
around the pupil at unchanged pitch. The optional `band_limit_factor` limits
each frequency axis to that fraction of Nyquist on nonzero drifts.
"""
struct LayeredFresnelAtmosphericPropagation{T<:AbstractFloat} <: AbstractAtmosphericFieldModel
    band_limit_factor::T
    chromatic_reference_wavelength::Union{Nothing,T}
end

struct AtmosphericFieldPropagationParams{T<:AbstractFloat,M<:AbstractAtmosphericFieldModel,V<:AbstractVector{Int},D<:AbstractVector{T},I<:AtmosphereIdentity}
    zero_padding::Int
    model::M
    layer_order::V
    layer_distances_m::D
    atmosphere_identity::I
end

struct AtmosphericFieldSlice{
    T<:AbstractFloat,
    S<:AbstractSource,
    W<:PupilFunction,
    F<:ElectricField,
    FP<:PupilFieldFormationPlan,
    P<:Union{Nothing,AbstractMatrix{T}},
    V,
    C<:AbstractVector{LayerRenderContext{T}},
}
    source::S
    wavefront::W
    field::F
    formation_plan::FP
    phase_buffer::P
    wave::V
    contexts::C
end

struct AtmosphericFieldPropagationState{
    T<:AbstractFloat,
    S<:AbstractVector,
    R<:AbstractMatrix{T},
}
    slices::S
    intensity::R
end

struct AtmosphericFieldPropagation{P<:AtmosphericFieldPropagationParams,S<:AtmosphericFieldPropagationState}
    params::P
    state::S
end

@inline atmospheric_field_execution_strategy(style::AbstractExecutionStyle, model::AbstractAtmosphericFieldModel) =
    atmospheric_field_execution_strategy(typeof(style), typeof(model))

@inline atmospheric_field_execution_strategy(::Type{<:ScalarCPUStyle}, ::Type{<:GeometricAtmosphericPropagation}) =
    GeometricFieldSynchronousStrategy()
@inline atmospheric_field_execution_strategy(::Type{<:AcceleratorStyle}, ::Type{<:GeometricAtmosphericPropagation}) =
    GeometricFieldAsyncStrategy()
@inline atmospheric_field_execution_strategy(::Type{<:ScalarCPUStyle}, ::Type{<:LayeredFresnelAtmosphericPropagation}) =
    LayeredFresnelFieldSynchronousStrategy()
@inline atmospheric_field_execution_strategy(::Type{<:AcceleratorStyle}, ::Type{<:LayeredFresnelAtmosphericPropagation}) =
    LayeredFresnelFieldAsyncStrategy()

function GeometricAtmosphericPropagation(; chromatic_reference_wavelength=nothing, T::Type{<:AbstractFloat}=Float64)
    ref = isnothing(chromatic_reference_wavelength) ? nothing :
        _converted_positive_finite(chromatic_reference_wavelength, T,
            "chromatic reference wavelength")
    return GeometricAtmosphericPropagation{T}(ref)
end

function LayeredFresnelAtmosphericPropagation(; band_limit_factor::Real=1.0,
    chromatic_reference_wavelength=nothing,
    T::Type{<:AbstractFloat}=Float64)
    factor = T(band_limit_factor)
    isfinite(factor) && zero(T) <= factor <= one(T) ||
        throw(InvalidConfiguration("band_limit_factor must be between 0 and 1"))
    ref = isnothing(chromatic_reference_wavelength) ? nothing :
        _converted_positive_finite(chromatic_reference_wavelength, T,
            "chromatic reference wavelength")
    return LayeredFresnelAtmosphericPropagation{T}(factor, ref)
end

@inline atmospheric_model_wavelength(model::AbstractAtmosphericFieldModel) = model.chromatic_reference_wavelength

function _layer_order_and_distances(atm, ::Type{T}) where {T<:AbstractFloat}
    order = FixedSizeVectorDefault{Int}(sortperm(atm.params.altitude; rev=true))
    distances = FixedSizeVectorDefault{T}(undef, length(order))
    @inbounds for k in eachindex(order)
        idx = order[k]
        next_alt = k == length(order) ? zero(T) : T(atm.params.altitude[order[k + 1]])
        distances[k] = max(zero(T), T(atm.params.altitude[idx]) - next_alt)
    end
    return order, distances
end

_prepare_atmospheric_wave(::GeometricAtmosphericPropagation, atm, input, src, distances, padding, T) =
    nothing

function _prepare_atmospheric_wave(model::LayeredFresnelAtmosphericPropagation,
        atm, input, src, distances, padding, T)
    all(iszero, distances) && return nothing
    isinf(source_height_m(src)) || throw(InvalidConfiguration(
        "layered Fresnel propagation requires a plane wave from an infinite source"))
    n = size(input.opd, 1)
    for layer in atm.layers
        _validate_drift_grid(layer, n, padding)
    end
    field = ElectricField(input, src; zero_padding=padding, T=T)
    return _prepare_layered_wave(field, input, distances, model)
end

# Frozen-flow screens repeat periodically. An evolving infinite screen
# has only its current finite buffer available for the drift.
_validate_drift_grid(::MovingAtmosphereLayer, n, padding) = nothing
function _validate_drift_grid(layer::InfiniteAtmosphereLayer, n, padding)
    padding <= div(size(layer.screen.state.phase_rad, 1), n) ||
        throw(InvalidConfiguration("Fresnel propagation grid exceeds the infinite-screen buffer"))
    return nothing
end

# Bind screen sampling to the wave's padded grid for standalone and graph callers.
function _prepare_atmospheric_wave_and_contexts(atm, input::PupilFunction,
    src::AbstractSource, zero_padding::Int, ::Type{T}, model, distances) where {T<:AbstractFloat}
    λ = _converted_positive_finite(wavelength(src), T, "atmospheric source wavelength")
    wave = _prepare_atmospheric_wave(model, atm, input, src, distances, zero_padding, T)
    n = isnothing(wave) ? size(input.opd, 1) : size(wave.values, 1)
    contexts = _build_layer_contexts(atm, input, src, model, λ, T, n)
    return wave, contexts, λ
end

function _build_field_slice(atm, input::PupilFunction, src::AbstractSource, zero_padding::Int,
    ::Type{T}, model, distances) where {T<:AbstractFloat}
    wave, contexts, _ = _prepare_atmospheric_wave_and_contexts(
        atm, input, src, zero_padding, T, model, distances)
    field = ElectricField(input, src; zero_padding=zero_padding, T=T)
    formation_plan = prepare_pupil_field(input, src, field)
    phase_buffer = isnothing(wave) ? similar(input.opd) : nothing
    return AtmosphericFieldSlice{T,typeof(src),typeof(input),typeof(field),
        typeof(formation_plan),typeof(phase_buffer),typeof(wave),typeof(contexts)}(
        src, input, field, formation_plan, phase_buffer, wave, contexts)
end

function _build_slices(atm, input::PupilFunction, src::AbstractSource, zero_padding::Int,
    ::Type{T}, model::AbstractAtmosphericFieldModel, distances) where {T<:AbstractFloat}
    slice = _build_field_slice(atm, input, src, zero_padding, T, model, distances)
    slices = FixedSizeVectorDefault{typeof(slice)}(undef, 1)
    slices[1] = slice
    return slices
end

function _build_slices(atm, input::PupilFunction, src::SpectralSource, zero_padding::Int,
    ::Type{T}, model::AbstractAtmosphericFieldModel, distances) where {T<:AbstractFloat}
    bundle = spectral_bundle(src)
    total_value = _converted_nonnegative_finite(
        source_radiometric_value(src), T,
        "spectral source radiometric value")
    first_sample = bundle.samples[1]
    first_wavelength = _converted_positive_finite(first_sample.wavelength,
        T, "spectral source wavelength")
    first_value = _converted_nonnegative_finite(
        total_value * first_sample.weight, T,
        "spectral source radiometric value")
    first_src = source_with_wavelength_and_radiometric_value(src,
        first_wavelength, first_value)
    first_slice = _build_field_slice(atm, input, first_src, zero_padding, T, model, distances)
    slices = FixedSizeVectorDefault{typeof(first_slice)}(undef, length(bundle))
    slices[1] = first_slice
    @inbounds for i in 2:length(bundle)
        sample = bundle.samples[i]
        sample_wavelength = _converted_positive_finite(sample.wavelength,
            T, "spectral source wavelength")
        sample_value = _converted_nonnegative_finite(
            total_value * sample.weight, T,
            "spectral source radiometric value")
        sample_src = source_with_wavelength_and_radiometric_value(src,
            sample_wavelength, sample_value)
        slices[i] = _build_field_slice(atm, input, sample_src, zero_padding, T, model, distances)
    end
    return slices
end

function AtmosphericFieldPropagation(atm::AbstractTimedAtmosphere,
    input::PupilFunction, src;
    model::AbstractAtmosphericFieldModel=GeometricAtmosphericPropagation(
        T=eltype(input.opd)),
    zero_padding::Int=1,
    T::Type{<:AbstractFloat}=eltype(input.opd))
    zero_padding >= 1 || throw(InvalidConfiguration("zero_padding must be >= 1"))
    eltype(input.opd) === T || throw(InvalidConfiguration(
        "atmospheric field numeric type must match its PupilFunction input"))
    require_same_backend(atm, input)
    atmosphere_numeric_type(atm) === T || throw(InvalidConfiguration(
        "atmospheric field numeric type must match atmosphere layer storage"))
    frozen_source = freeze_source(src)
    order, distances = _layer_order_and_distances(atm, T)
    slices = _build_slices(atm, input, frozen_source, zero_padding, T, model, distances)
    intensity = similar(first(slices).field.values, T,
        size(first(slices).field.values)...)
    fill!(intensity, zero(T))
    identity = atmosphere_identity(atm)
    params = AtmosphericFieldPropagationParams{T, typeof(model), typeof(order),
        typeof(distances),typeof(identity)}(
        zero_padding,
        model,
        order,
        distances,
        identity,
    )
    state = AtmosphericFieldPropagationState{T, typeof(slices), typeof(intensity)}(slices, intensity)
    return AtmosphericFieldPropagation(params, state)
end

@inline function _chromatic_shift_scale(model::AbstractAtmosphericFieldModel, λ::T) where {T<:AbstractFloat}
    ref = atmospheric_model_wavelength(model)
    return isnothing(ref) ? one(T) : T(ref / λ)
end

function _build_layer_contexts(atm, input::PupilFunction, src::AbstractSource,
    model::AbstractAtmosphericFieldModel, λ::Real,
    ::Type{T}, n=size(input.opd, 1)) where {T<:AbstractFloat}
    crop_shift = T(isodd(n - size(input.opd, 1))) / 2
    shift_scale = _chromatic_shift_scale(model, T(λ))
    contexts = FixedSizeVectorDefault{LayerRenderContext{T}}(undef, length(atm.layers))
    @inbounds for i in eachindex(atm.layers)
        ctx = layer_render_context(src, layer_altitude(atm.layers[i]),
            input.metadata.sampling, T)
        contexts[i] = LayerRenderContext{T}(
            ctx.shift_x * shift_scale + crop_shift * ctx.footprint_scale,
            ctx.shift_y * shift_scale + crop_shift * ctx.footprint_scale,
            ctx.footprint_scale,
        )
    end
    return contexts
end

function _propagate_slice!(::GeometricFieldSynchronousStrategy,
    slice::AtmosphericFieldSlice{T}, prop::AtmosphericFieldPropagation,
    atm::AbstractTimedAtmosphere) where {T<:AbstractFloat}
    field = _propagate_slice!(GeometricFieldAsyncStrategy(), slice, prop, atm)
    synchronize_backend!(execution_style(field.values))
    return field
end

function _propagate_slice!(::GeometricFieldAsyncStrategy,
    slice::AtmosphericFieldSlice{T}, prop::AtmosphericFieldPropagation,
    atm::AbstractTimedAtmosphere) where {T<:AbstractFloat}
    fill_electric_field_async!(slice.field, slice.wavefront,
        slice.formation_plan)
    @inbounds for idx in prop.params.layer_order
        layer = atm.layers[idx]
        render_layer!(slice.phase_buffer, layer, slice.contexts[idx])
        apply_phase_async!(slice.field, slice.phase_buffer,
            slice.formation_plan; units=:opd)
    end
    return slice.field
end

function _propagate_slice!(
    ::Union{LayeredFresnelFieldSynchronousStrategy,LayeredFresnelFieldAsyncStrategy},
    slice::AtmosphericFieldSlice{T}, prop::AtmosphericFieldPropagation,
    atm::AbstractTimedAtmosphere) where {T<:AbstractFloat}
    isnothing(slice.wave) && return _propagate_slice!(GeometricFieldSynchronousStrategy(),
        slice, prop, atm)
    incident = _enqueue_layered_wave!(slice.wave, prop.params.layer_order,
        (atm, slice.contexts))
    fill_electric_field_async!(slice.field, slice.wavefront, slice.formation_plan)
    _complex_hadamard!(execution_style(slice.field.values), slice.field.values, incident)
    return slice.field
end

function _validate_field_epoch(prop::AtmosphericFieldPropagation,
    atm::AbstractTimedAtmosphere, epoch::AtmosphereEpoch)
    _validate_epoch_identity(prop.params.atmosphere_identity, atm, epoch)
    n_layers = length(atm.layers)
    length(prop.params.layer_order) == n_layers ||
        throw(AtmosphereEpochError(
            "atmosphere layer shape changed after field renderer preparation"))
    @inbounds for slice in prop.state.slices
        length(slice.contexts) == n_layers || throw(AtmosphereEpochError(
            "atmosphere layer shape changed after field renderer preparation"))
    end
    return epoch
end

function propagate_atmosphere_field!(prop::AtmosphericFieldPropagation,
    atm::AbstractTimedAtmosphere, epoch::AtmosphereEpoch)
    _validate_field_epoch(prop, atm, epoch)
    length(prop.state.slices) == 1 || throw(InvalidConfiguration(
        "monochromatic atmosphere propagation requires a monochromatic workspace"))
    slice = prop.state.slices[1]
    strategy = atmospheric_field_execution_strategy(execution_style(slice.field.values),
        prop.params.model)
    return _propagate_slice!(strategy, slice, prop, atm)
end

function propagate_atmosphere_field!(field::ElectricField,
    prop::AtmosphericFieldPropagation, atm::AbstractTimedAtmosphere,
    epoch::AtmosphereEpoch)
    _validate_field_epoch(prop, atm, epoch)
    length(prop.state.slices) == 1 || throw(InvalidConfiguration(
        "monochromatic atmosphere propagation requires a monochromatic workspace"))
    prepared = prop.state.slices[1].field
    size(field.values) == size(prepared.values) ||
        throw(DimensionMismatchError("ElectricField size must match propagated atmosphere field size"))
    field.metadata == prepared.metadata || throw(InvalidConfiguration(
        "ElectricField metadata must match propagated atmosphere field metadata"))
    validate_plane_storage(field.metadata, field.values;
        label="atmospheric ElectricField destination")
    propagated = propagate_atmosphere_field!(prop, atm, epoch)
    copyto!(field.values, propagated.values)
    return field
end

function _validate_atmospheric_intensity_destination(out::AbstractMatrix{T},
    prop::AtmosphericFieldPropagation) where {T<:AbstractFloat}
    prepared = prop.state.intensity
    size(out) == size(prepared) ||
        throw(DimensionMismatchError("atmospheric intensity output must match propagated field size"))
    eltype(out) === eltype(prepared) || throw(InvalidConfiguration(
        "atmospheric intensity numeric type does not match prepared output"))
    typeof(backend(out)) === typeof(backend(prepared)) ||
        throw(InvalidConfiguration(
            "atmospheric intensity backend does not match prepared output"))
    compute_device(out) == compute_device(prepared) || throw(InvalidConfiguration(
        "atmospheric intensity destination is on a different compute device"))
    return out
end

function atmospheric_intensity!(out::AbstractMatrix{T},
    prop::AtmosphericFieldPropagation, atm::AbstractTimedAtmosphere,
    epoch::AtmosphereEpoch) where {T<:AbstractFloat}
    _validate_field_epoch(prop, atm, epoch)
    _validate_atmospheric_intensity_destination(out, prop)
    if length(prop.state.slices) == 1
        slice = prop.state.slices[1]
        strategy = atmospheric_field_execution_strategy(execution_style(slice.field.values),
            prop.params.model)
        _propagate_slice!(strategy, slice, prop, atm)
        intensity!(out, slice.field)
        return out
    end
    return _spectral_atmospheric_intensity!(execution_style(out), out, prop,
        atm)
end

@inline _field_intensity_accumulator(
    ::Union{GeometricFieldSynchronousStrategy,LayeredFresnelFieldSynchronousStrategy},
) = _accumulate_field_intensity!

@inline _field_intensity_accumulator(
    ::Union{GeometricFieldAsyncStrategy,LayeredFresnelFieldAsyncStrategy},
) = _accumulate_field_intensity_async!

function _spectral_atmospheric_intensity!(style::AbstractExecutionStyle, out::AbstractMatrix{T},
    prop::AtmosphericFieldPropagation{<:AtmosphericFieldPropagationParams{T}},
    atm::AbstractTimedAtmosphere) where {T<:AbstractFloat}
    fill!(out, zero(T))
    strategy = atmospheric_field_execution_strategy(style, prop.params.model)
    accumulate! = _field_intensity_accumulator(strategy)
    @inbounds for slice in prop.state.slices
        _propagate_slice!(strategy, slice, prop, atm)
        accumulate!(out, slice.field)
    end
    synchronize_backend!(style)
    return out
end

function atmospheric_intensity!(prop::AtmosphericFieldPropagation,
    atm::AbstractTimedAtmosphere, epoch::AtmosphereEpoch)
    atmospheric_intensity!(prop.state.intensity, prop, atm, epoch)
    return prop.state.intensity
end
