@inline _pupil_field_sample(amplitude, opd, amplitude_scale, opd_to_cycles) =
    amplitude_scale * amplitude * cispi(opd_to_cycles * opd)

@inline _pupil_sample_phase(value, ::Nothing, i, j) = value
@inline _pupil_sample_phase(value, phases::AbstractVector, i, j) =
    value * @inbounds(phases[i + j - 1])

@kernel function fill_pupil_field_kernel!(out, amplitude, opd, phases,
    amplitude_scale, opd_to_cycles, ox::Int, oy::Int, n::Int, n_pad::Int)
    i, j = @index(Global, NTuple)
    if i <= n_pad && j <= n_pad
        xi = i - ox
        yj = j - oy
        value = zero(eltype(out))
        if 1 <= xi <= n && 1 <= yj <= n
            @inbounds value = _pupil_field_sample(amplitude[xi, yj], opd[xi, yj],
                amplitude_scale, opd_to_cycles)
            value = _pupil_sample_phase(value, phases, i, j)
        end
        @inbounds out[i, j] = value
    end
end

@kernel function apply_phase_opd_kernel!(field, phase_or_opd, opd_to_cycles, ox::Int, oy::Int, n::Int,
    full_field::Bool)
    i, j = @index(Global, NTuple)
    if i <= size(phase_or_opd, 1) && j <= size(phase_or_opd, 2)
        fi = full_field ? i : i + ox
        fj = full_field ? j : j + oy
        @inbounds field[fi, fj] *= cispi(opd_to_cycles * phase_or_opd[i, j])
    end
end

@kernel function apply_phase_rad_kernel!(field, phase_or_opd, ox::Int, oy::Int, n::Int, full_field::Bool)
    i, j = @index(Global, NTuple)
    if i <= size(phase_or_opd, 1) && j <= size(phase_or_opd, 2)
        fi = full_field ? i : i + ox
        fj = full_field ? j : j + oy
        @inbounds field[fi, fj] *= cis(phase_or_opd[i, j])
    end
end

@kernel function apply_amplitude_kernel!(field, amplitude, ox::Int, oy::Int, n::Int, full_field::Bool)
    i, j = @index(Global, NTuple)
    if i <= size(amplitude, 1) && j <= size(amplitude, 2)
        fi = full_field ? i : i + ox
        fj = full_field ? j : j + oy
        @inbounds field[fi, fj] *= amplitude[i, j]
    end
end

# Normalize the amplitude before squaring. A raw FFT magnitude can overflow
# when squared even if the resulting focal-plane intensity is finite.
@inline _scaled_abs2(z, ::Nothing) = abs2(z)
@inline _scaled_abs2(z, amplitude_scale) = abs2(z * amplitude_scale)

@kernel function intensity_kernel!(out, field, amplitude_scale, n::Int, m::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= m
        @inbounds out[i, j] = _scaled_abs2(field[i, j], amplitude_scale)
    end
end

@kernel function accumulate_abs2_kernel!(out, field, n::Int, m::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= m
        @inbounds out[i, j] += abs2(field[i, j])
    end
end

struct _PupilFieldFormationToken end

"""
Reusable mapping from pupil amplitude and optical path difference to a complex
field at the configured wavelength. Construct with [`prepare_pupil_field`](@ref).
"""
struct PupilFieldFormationPlan{
    T<:AbstractFloat,
    I<:OpticalPlaneMetadata,
    O<:OpticalPlaneMetadata,
    C<:Union{Nothing,AbstractVector{Complex{T}}},
}
    input_metadata::I
    output_metadata::O
    embedding_offsets::NTuple{2,Int}
    amplitude_scale::T
    opd_to_cycles::T
    centering_phases::C

    function PupilFieldFormationPlan(::_PupilFieldFormationToken, input::I, output::O,
        offsets::NTuple{2,Int}, amplitude_scale::T, opd_to_cycles::T, phases::C) where {
        T<:AbstractFloat,I<:OpticalPlaneMetadata,O<:OpticalPlaneMetadata,
        C<:Union{Nothing,AbstractVector{Complex{T}}},
    }
        return new{T,I,O,C}(input, output, offsets, amplitude_scale, opd_to_cycles, phases)
    end
end

@inline function field_embedding_offsets(resolution::Int, padded_resolution::Int)
    return div(padded_resolution - resolution, 2), div(padded_resolution - resolution, 2)
end

@inline function field_active_axes(plan::PupilFieldFormationPlan)
    ox, oy = plan.embedding_offsets
    n, m = plan.input_metadata.dimensions
    return (ox + 1:ox + n, oy + 1:oy + m)
end

@inline source_field_normalization(::PhysicalPhotonIrradianceSource) =
    PhotonRateNormalization()
@inline source_field_normalization(::NormalizedTestSource) =
    DimensionlessNormalization()
@inline source_field_measure(::AbstractSourceRadiometry) =
    CellIntegratedMeasure()

function _pupil_field_metadata(
    wavefront::PupilFunction,
    src::AbstractSource,
    values::AbstractMatrix{Complex{T}},
    normalization::AbstractOpticalNormalization,
    spatial_measure::AbstractSpatialMeasure,
    coherence::AbstractCombinationPolicy,
) where {T<:AbstractFloat}
    return OpticalPlaneMetadata(
        PupilPlane(),
        values;
        coordinate_domain=MetricCoordinates(),
        sampling=wavefront.metadata.sampling,
        centering=wavefront.metadata.centering,
        orientation=wavefront.metadata.orientation,
        spectral=MonochromaticChannel(wavelength(src)),
        normalization=normalization,
        spatial_measure=spatial_measure,
        coherence=coherence,
    )
end

function ElectricField(wavefront::PupilFunction, src::AbstractSource;
    zero_padding::Int=1,
    T::Type{<:AbstractFloat}=eltype(wavefront.opd),
    normalization::AbstractOpticalNormalization=
        source_field_normalization(source_radiometry(src)),
    spatial_measure::AbstractSpatialMeasure=
        source_field_measure(source_radiometry(src)),
    coherence::AbstractCombinationPolicy=CoherentFieldCombination())
    zero_padding >= 1 || throw(InvalidConfiguration("zero_padding must be >= 1"))
    n, m = wavefront.metadata.dimensions
    n == m || throw(DimensionMismatchError(
        "PupilFunction must be square to prepare an ElectricField"))
    n_pad = Base.checked_mul(n, zero_padding)
    values = similar(wavefront.opd, Complex{T}, n_pad, n_pad)
    fill!(values, zero(eltype(values)))
    metadata = _pupil_field_metadata(
        wavefront,
        src,
        values,
        normalization,
        spatial_measure,
        coherence,
    )
    return ElectricField(metadata, values)
end

@inline electric_field_wavelength(field::ElectricField) =
    electric_field_wavelength(field.metadata.spectral)
@inline electric_field_wavelength(channel::MonochromaticChannel) =
    channel.wavelength_m
function electric_field_wavelength(::AbstractSpectralCoordinate)
    throw(InvalidConfiguration(
        "ElectricField must declare a monochromatic wavelength"))
end

"""
    prepare_pupil_field(pupil, source, field; center_even_grid=false, amplitude_scale=nothing)

Form a physical pupil field with phase determined by its OPD. Fraunhofer
propagation accounts for the focal grid origin. Set `center_even_grid=true`
only to explicitly modulate an even pupil for a raw FFT consumer.
"""
function prepare_pupil_field(wavefront::PupilFunction, src::AbstractSource,
    field::ElectricField; center_even_grid::Bool=false, amplitude_scale::Union{Real,Nothing}=nothing)
    n = size(field.values, 1)
    phases = center_even_grid && iseven(n) ? _fraunhofer_centering_phases(field.values, n) : nothing
    return _prepare_pupil_field(wavefront, src, field, phases; amplitude_scale)
end

function _validate_formation_pupil(wavefront::PupilFunction)
    validate_plane_storage(wavefront.metadata, wavefront.amplitude;
        label="pupil-wavefront amplitude")
    validate_plane_storage(wavefront.metadata, wavefront.opd;
        label="pupil-wavefront OPD")
    size(wavefront.support) == wavefront.metadata.dimensions || throw(
        DimensionMismatchError(
            "pupil-wavefront support dimensions must match its metadata"))
    typeof(backend(wavefront.support)) === typeof(backend(wavefront)) ||
        throw(InvalidConfiguration(
            "pupil-wavefront support backend must match its optical storage"))
    compute_device(wavefront.support) == wavefront.metadata.device || throw(
        InvalidConfiguration(
            "pupil-wavefront support must occupy the same compute device as its optical storage"))
    require_metric_coordinates(wavefront.metadata;
        label="pupil-field input PupilFunction")
    typeof(wavefront.metadata.kind) === PupilPlane ||
        throw(InvalidConfiguration(
            "pupil-field formation requires a pupil-plane wavefront"))
    return nothing
end

# An explicitly supplied field declares the precision of its spectral channel.
function _require_field_wavelength(field, src)
    λ = electric_field_wavelength(field)
    λ == typeof(λ)(wavelength(src)) || throw(InvalidConfiguration(
        "source wavelength must match ElectricField wavelength"))
    return λ
end

function _prepare_pupil_field(wavefront::PupilFunction, src::AbstractSource,
    field::ElectricField, phases; amplitude_scale=nothing)
    _validate_formation_pupil(wavefront)
    validate_plane_storage(field.metadata, field.values;
        label="electric field")
    require_centered_plane_geometry(wavefront.metadata;
        label="PupilFunction")
    require_metric_coordinates(field.metadata;
        label="pupil-field output ElectricField")
    typeof(field.metadata.kind) === PupilPlane ||
        throw(InvalidConfiguration(
            "pupil-field formation requires a pupil-plane ElectricField"))
    typeof(backend(wavefront)) === typeof(backend(field)) || throw(
        InvalidConfiguration(
            "PupilFunction and ElectricField backends must match"))
    wavefront.metadata.device == field.metadata.device ||
        throw(InvalidConfiguration(
            "PupilFunction and ElectricField must occupy the same compute device"))
    wavefront.metadata.sampling == field.metadata.sampling ||
        throw(InvalidConfiguration(
            "PupilFunction and ElectricField sampling must match"))
    wavefront.metadata.orientation == field.metadata.orientation ||
        throw(InvalidConfiguration(
            "PupilFunction and ElectricField axis orientation must match"))
    eltype(wavefront.opd) === real(eltype(field.values)) ||
        throw(InvalidConfiguration(
            "PupilFunction and ElectricField real numeric types must match"))
    λ = _require_field_wavelength(field, src)

    n, m = wavefront.metadata.dimensions
    n_pad, m_pad = field.metadata.dimensions
    n == m && n_pad == m_pad || throw(DimensionMismatchError(
        "pupil-field formation requires square input and output grids"))
    n_pad % n == 0 || throw(DimensionMismatchError(
        "ElectricField dimensions must be an integer multiple of the pupil grid"))
    require_centered_plane_geometry(field.metadata; centering=wavefront.metadata.centering,
        label="ElectricField")
    T = eltype(wavefront.opd)
    ox, oy = field_embedding_offsets(n, n_pad)
    pixel_area = _pupil_cell_area(wavefront)
    resolved_amplitude_scale = _resolve_pupil_amplitude_scale(
        source_radiometry(src), wavefront, field.metadata, src,
        pixel_area, amplitude_scale, T)
    isfinite(resolved_amplitude_scale) &&
        resolved_amplitude_scale >= zero(T) || throw(InvalidConfiguration(
        "pupil-field amplitude scale must be finite and non-negative after conversion to $(T)"))
    return PupilFieldFormationPlan(
        _PupilFieldFormationToken(),
        wavefront.metadata,
        field.metadata,
        (ox, oy),
        resolved_amplitude_scale,
        T(2.0 / λ),
        phases,
    )
end

function _resolve_pupil_amplitude_scale(
    radiometry::AbstractSourceRadiometry, wavefront::PupilFunction,
    metadata::OpticalPlaneMetadata, src::AbstractSource, pixel_area,
    ::Nothing, ::Type{T}) where {T<:AbstractFloat}
    _require_source_field_contract(radiometry, metadata)
    return _default_pupil_amplitude_scale(radiometry, wavefront, src,
        pixel_area, T)
end

function _resolve_pupil_amplitude_scale(::AbstractSourceRadiometry,
    ::PupilFunction, metadata::OpticalPlaneMetadata, ::AbstractSource,
    pixel_area, amplitude_scale::Real, ::Type{T}) where {T<:AbstractFloat}
    _require_dimensionless_field_normalization(metadata.normalization)
    _require_dimensionless_field_measure(metadata.spatial_measure)
    _require_coherent_field(metadata.coherence)
    return T(amplitude_scale)
end

@inline _require_dimensionless_field_normalization(
    ::DimensionlessNormalization) = nothing
function _require_dimensionless_field_normalization(
    ::AbstractOpticalNormalization)
    throw(InvalidConfiguration(
        "an explicit pupil-field amplitude scale requires dimensionless field metadata"))
end

@inline _require_dimensionless_field_measure(::PointSampledMeasure) = nothing
@inline _require_dimensionless_field_measure(::CellIntegratedMeasure) = nothing
function _require_dimensionless_field_measure(::AbstractSpatialMeasure)
    throw(InvalidConfiguration(
        "dimensionless source fields must be point-sampled or cell-integrated"))
end


@inline function _require_source_field_contract(
    ::PhysicalPhotonIrradianceSource, metadata::OpticalPlaneMetadata)
    _require_physical_field_normalization(metadata.normalization)
    _require_cell_integrated_field(metadata.spatial_measure)
    _require_coherent_field(metadata.coherence)
    return nothing
end

@inline function _require_source_field_contract(::NormalizedTestSource,
    metadata::OpticalPlaneMetadata)
    _require_normalized_field_normalization(metadata.normalization)
    _require_cell_integrated_field(metadata.spatial_measure)
    _require_coherent_field(metadata.coherence)
    return nothing
end

@inline _require_physical_field_normalization(::PhotonRateNormalization) =
    nothing
function _require_physical_field_normalization(::AbstractOpticalNormalization)
    throw(InvalidConfiguration(
        "physical sources require photon-rate field normalization"))
end

@inline _require_normalized_field_normalization(
    ::DimensionlessNormalization) = nothing
function _require_normalized_field_normalization(
    ::AbstractOpticalNormalization)
    throw(InvalidConfiguration(
        "normalized sources require dimensionless field normalization"))
end

@inline _require_cell_integrated_field(::CellIntegratedMeasure) = nothing
function _require_cell_integrated_field(::AbstractSpatialMeasure)
    throw(InvalidConfiguration(
        "source fields must use a cell-integrated spatial measure"))
end

@inline _require_coherent_field(::CoherentFieldCombination) = nothing
function _require_coherent_field(::AbstractCombinationPolicy)
    throw(InvalidConfiguration(
        "source fields must declare coherent field combination"))
end


@inline function _default_pupil_amplitude_scale(
    ::PhysicalPhotonIrradianceSource, ::PupilFunction, src::AbstractSource,
    pixel_area, ::Type{T}) where {T<:AbstractFloat}
    return _photon_amplitude_scale(src, pixel_area, T)
end

@inline function _photon_amplitude_scale(src, pixel_area, ::Type{T}) where {T<:AbstractFloat}
    rate_per_sample = _converted_nonnegative_finite(
        photon_irradiance(src) * pixel_area, T,
        "pupil-field photon rate per sample")
    return sqrt(rate_per_sample)
end


function _default_pupil_amplitude_scale(::NormalizedTestSource,
    wavefront::PupilFunction, src::AbstractSource, pixel_area,
    ::Type{T}) where {T<:AbstractFloat}
    transmitted = T(sum(abs2, wavefront.amplitude))
    transmitted > zero(T) || throw(InvalidConfiguration(
        "normalized pupil field requires non-zero transmitting amplitude"))
    source_value = _converted_nonnegative_finite(
        source_radiometric_value(src), T,
        "normalized pupil-field source power")
    return sqrt(source_value / transmitted)
end

function _pupil_field_coefficients(pupil::PupilFunction, src::AbstractSource,
    ::Type{T}) where {T<:AbstractFloat}
    amplitude_scale = _photon_amplitude_scale(src, _pupil_cell_area(pupil), T)
    λ = _converted_positive_finite(wavelength(src), T, "pupil-field wavelength")
    return (; amplitude_scale, opd_to_cycles=T(2) / λ)
end

# A raw FFT consumer supplies its own grid convention and phase modulation.
# Bind its samples directly so it can also choose its FFT precision.
struct PreparedPupilSamples{A<:AbstractMatrix,P<:PupilFunction,T<:AbstractFloat}
    destination::A
    pupil::P
    amplitude_scale::T
    opd_to_cycles::T
end

"""
    prepare_pupil_field(pupil, source, samples::AbstractMatrix{<:Complex})

Bind a monochromatic physical source and live pupil to a caller-owned square FFT
buffer. The squared magnitude of each sample is its cell-integrated photon rate.
Each fill embeds the pupil at integer offsets and clears the padding. The FFT
consumer supplies any centering phasor.
Execute with `fill_electric_field_async!(prepared)`.
"""
function prepare_pupil_field(pupil::PupilFunction, src::AbstractSource,
    samples::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    require_leaf_source(src, "pupil FFT sample formation")
    Base.require_one_based_indexing(samples, pupil.amplitude, pupil.opd)
    _validate_formation_pupil(pupil)
    n, m = pupil.metadata.dimensions
    pad = size(samples, 1)
    n == m && n > 0 &&
        size(samples, 2) == pad && pad >= n && rem(pad, n) == 0 ||
        throw(DimensionMismatchError(
            "pupil samples require a square pupil and an integer-padded square destination"))
    require_same_backend(samples, pupil)
    compute_device(samples) == pupil.metadata.device || throw(InvalidConfiguration(
        "pupil and FFT samples must occupy the same compute device"))
    any(a -> Base.mightalias(samples, a), (pupil.amplitude, pupil.opd, pupil.support)) &&
        throw(InvalidConfiguration("FFT samples must not alias the input pupil"))
    coefficients = _pupil_field_coefficients(pupil, src, T)
    return PreparedPupilSamples(samples, pupil, coefficients.amplitude_scale, coefficients.opd_to_cycles)
end

"""
Submit prepared pupil-field formation. Keep the bound input and output storage valid
until execution completes.
"""
function fill_electric_field_async!(prepared::PreparedPupilSamples)
    out, pupil = prepared.destination, prepared.pupil
    offsets = field_embedding_offsets(size(pupil.opd, 1), size(out, 1))
    _fill_pupil_samples!(execution_style(out), launch_kernel_async!, out, pupil,
        nothing, prepared.amplitude_scale, prepared.opd_to_cycles, offsets)
    return out
end

"""
Write complex field samples from the prepared pupil data into the destination electric
field.
"""
function fill_electric_field!(field::ElectricField,
    wavefront::PupilFunction, plan::PupilFieldFormationPlan)
    return _fill_electric_field!(execution_style(field.values), field, wavefront, plan)
end

function fill_electric_field_async!(field::ElectricField,
    wavefront::PupilFunction, plan::PupilFieldFormationPlan)
    return _fill_electric_field!(execution_style(field.values), field, wavefront,
        plan, launch_kernel_async!)
end

function _fill_electric_field!(style, field::ElectricField, wavefront::PupilFunction,
    plan::PupilFieldFormationPlan, launch!::F=launch_kernel!) where {F}
    field.metadata == plan.output_metadata || throw(InvalidConfiguration(
        "ElectricField metadata does not match its prepared formation plan"))
    wavefront.metadata == plan.input_metadata || throw(InvalidConfiguration(
        "PupilFunction metadata does not match its prepared formation plan"))
    _fill_pupil_samples!(style, launch!, field.values,
        wavefront, plan.centering_phases, plan.amplitude_scale, plan.opd_to_cycles,
        plan.embedding_offsets)
    return field
end

function _fill_pupil_samples!(::ScalarCPUStyle, launch!, out, pupil, phases,
    amplitude_scale, opd_to_cycles, (ox, oy))
    fill!(out, zero(eltype(out)))
    @inbounds for j in axes(pupil.opd, 2), i in axes(pupil.opd, 1)
        value = _pupil_field_sample(pupil.amplitude[i, j], pupil.opd[i, j],
            amplitude_scale, opd_to_cycles)
        out[i + ox, j + oy] = _pupil_sample_phase(value, phases, i + ox, j + oy)
    end
    return out
end

function _fill_pupil_samples!(style::AcceleratorStyle, launch!::F, out, pupil,
    phases, amplitude_scale, opd_to_cycles, (ox, oy)) where {F}
    launch!(style, fill_pupil_field_kernel!, out, pupil.amplitude, pupil.opd, phases,
        amplitude_scale, opd_to_cycles, ox, oy, size(pupil.opd, 1), size(out, 1);
        ndrange=size(out))
    return out
end

function field_target_view(field::ElectricField, input::AbstractMatrix,
    plan::Union{PupilFieldFormationPlan,Nothing}=nothing)
    if size(input) == size(field.values)
        return field.values
    elseif !isnothing(plan) && size(input) == plan.input_metadata.dimensions
        active_axes = field_active_axes(plan)
        return @view field.values[active_axes...]
    end
    throw(DimensionMismatchError(
        "field map size must match the full field or prepared active pupil"))
end

function apply_phase!(field::ElectricField, phase_or_opd::AbstractMatrix; units::Symbol=:opd)
    _apply_phase!(execution_style(field.values), field, phase_or_opd, units,
        nothing)
    return field
end

function apply_phase!(field::ElectricField, phase_or_opd::AbstractMatrix,
    plan::PupilFieldFormationPlan; units::Symbol=:opd)
    _apply_phase!(execution_style(field.values), field, phase_or_opd, units,
        plan)
    return field
end

function apply_phase_async!(field::ElectricField,
    phase_or_opd::AbstractMatrix,
    plan::Union{PupilFieldFormationPlan,Nothing}=nothing; units::Symbol=:opd)
    _apply_phase_async!(execution_style(field.values), field, phase_or_opd,
        units, plan)
    return field
end

function _phase_target_layout(field::ElectricField,
    input::AbstractMatrix,
    plan::Union{PupilFieldFormationPlan,Nothing})
    if size(input) == size(field.values)
        return true, 0, 0
    elseif !isnothing(plan) && size(input) == plan.input_metadata.dimensions
        ox, oy = plan.embedding_offsets
        return false, ox, oy
    end
    throw(DimensionMismatchError(
        "field map size must match the full field or prepared active pupil"))
end

function _apply_phase!(::ScalarCPUStyle, field::ElectricField,
    phase_or_opd::AbstractMatrix, units::Symbol,
    plan::Union{PupilFieldFormationPlan,Nothing})
    target = field_target_view(field, phase_or_opd, plan)
    if units === :opd
        T = real(eltype(field.values))
        opd_to_cycles = T(2) / T(electric_field_wavelength(field))
        @. target *= cispi(opd_to_cycles * phase_or_opd)
        return field
    elseif units === :phase
        @. target *= cis(phase_or_opd)
        return field
    end
    throw(InvalidConfiguration("units must be :opd or :phase"))
end

function _apply_phase!(style::AcceleratorStyle, field::ElectricField,
    phase_or_opd::AbstractMatrix, units::Symbol,
    plan::Union{PupilFieldFormationPlan,Nothing})
    full_field, ox, oy = _phase_target_layout(field, phase_or_opd, plan)
    if units === :opd
        T = real(eltype(field.values))
        opd_to_cycles = T(2) / T(electric_field_wavelength(field))
        launch_kernel!(style, apply_phase_opd_kernel!, field.values,
            phase_or_opd, opd_to_cycles, ox, oy,
            isnothing(plan) ? size(field.values, 1) :
                plan.input_metadata.dimensions[1],
            full_field; ndrange=size(phase_or_opd))
        return field
    elseif units === :phase
        launch_kernel!(style, apply_phase_rad_kernel!, field.values,
            phase_or_opd, ox, oy,
            isnothing(plan) ? size(field.values, 1) :
                plan.input_metadata.dimensions[1],
            full_field; ndrange=size(phase_or_opd))
        return field
    end
    throw(InvalidConfiguration("units must be :opd or :phase"))
end

function _apply_phase_async!(::ScalarCPUStyle, field::ElectricField,
    phase_or_opd::AbstractMatrix, units::Symbol,
    plan::Union{PupilFieldFormationPlan,Nothing})
    return _apply_phase!(ScalarCPUStyle(), field, phase_or_opd, units, plan)
end

function _apply_phase_async!(style::AcceleratorStyle,
    field::ElectricField, phase_or_opd::AbstractMatrix, units::Symbol,
    plan::Union{PupilFieldFormationPlan,Nothing})
    full_field, ox, oy = _phase_target_layout(field, phase_or_opd, plan)
    if units === :opd
        T = real(eltype(field.values))
        opd_to_cycles = T(2) / T(electric_field_wavelength(field))
        launch_kernel_async!(style, apply_phase_opd_kernel!, field.values,
            phase_or_opd, opd_to_cycles, ox, oy,
            isnothing(plan) ? size(field.values, 1) :
                plan.input_metadata.dimensions[1],
            full_field; ndrange=size(phase_or_opd))
        return field
    elseif units === :phase
        launch_kernel_async!(style, apply_phase_rad_kernel!, field.values,
            phase_or_opd, ox, oy,
            isnothing(plan) ? size(field.values, 1) :
                plan.input_metadata.dimensions[1],
            full_field; ndrange=size(phase_or_opd))
        return field
    end
    throw(InvalidConfiguration("units must be :opd or :phase"))
end

function apply_amplitude!(field::ElectricField, amplitude::AbstractMatrix)
    _apply_amplitude!(execution_style(field.values), field, amplitude, nothing)
    return field
end

function apply_amplitude!(field::ElectricField, amplitude::AbstractMatrix,
    plan::PupilFieldFormationPlan)
    _apply_amplitude!(execution_style(field.values), field, amplitude, plan)
    return field
end

function _apply_amplitude!(::ScalarCPUStyle, field::ElectricField,
    amplitude::AbstractMatrix,
    plan::Union{PupilFieldFormationPlan,Nothing})
    target = field_target_view(field, amplitude, plan)
    @. target *= amplitude
    return field
end

function _apply_amplitude!(style::AcceleratorStyle, field::ElectricField,
    amplitude::AbstractMatrix,
    plan::Union{PupilFieldFormationPlan,Nothing})
    full_field, ox, oy = _phase_target_layout(field, amplitude, plan)
    launch_kernel!(style, apply_amplitude_kernel!, field.values, amplitude,
        ox, oy,
        isnothing(plan) ? size(field.values, 1) :
            plan.input_metadata.dimensions[1],
        full_field; ndrange=size(amplitude))
    return field
end

"""Write `abs2` of each sample of `field` in its current plane to `out`."""
function intensity!(out::AbstractMatrix{T}, field::ElectricField) where {T<:AbstractFloat}
    size(out) == size(field.values) ||
        throw(DimensionMismatchError("intensity output must match ElectricField size"))
    require_same_backend(out, field)
    _intensity!(execution_style(out), out, field.values)
    return out
end

function intensity_async!(out::AbstractMatrix{T}, field::ElectricField) where {T<:AbstractFloat}
    size(out) == size(field.values) ||
        throw(DimensionMismatchError("intensity output must match ElectricField size"))
    require_same_backend(out, field)
    _intensity_async!(execution_style(out), out, field.values)
    return out
end

function _intensity!(style, out, field_values)
    _intensity_async!(style, out, field_values)
    synchronize_backend!(style)
    return out
end

function _intensity_async!(::ScalarCPUStyle, out::AbstractMatrix{T},
    field_values::AbstractMatrix{Complex{T}}, amplitude_scale=nothing) where {T<:AbstractFloat}
    out .= _scaled_abs2.(field_values, amplitude_scale)
    return out
end

function _intensity_async!(style::AcceleratorStyle, out::AbstractMatrix{T},
    field_values::AbstractMatrix{Complex{T}}, amplitude_scale=nothing) where {T<:AbstractFloat}
    launch_kernel_async!(style, intensity_kernel!, out, field_values, amplitude_scale,
        size(out, 1), size(out, 2); ndrange=size(out))
    return out
end

function _accumulate_field_intensity_async!(out::AbstractMatrix{T}, field::ElectricField) where {T<:AbstractFloat}
    size(out) == size(field.values) ||
        throw(DimensionMismatchError("intensity output must match ElectricField size"))
    require_same_backend(out, field)
    _accumulate_intensity_async!(execution_style(out), out, field.values)
    return out
end

function _accumulate_intensity_async!(::ScalarCPUStyle, out::AbstractMatrix{T}, field_values::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    @. out += abs2(field_values)
    return out
end

function _accumulate_intensity_async!(style::AcceleratorStyle, out::AbstractMatrix{T}, field_values::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    launch_kernel_async!(style, accumulate_abs2_kernel!, out, field_values, size(out, 1), size(out, 2); ndrange=size(out))
    return out
end
