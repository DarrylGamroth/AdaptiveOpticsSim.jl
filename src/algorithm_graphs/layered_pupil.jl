# A wavelength-specific pupil retains both scintillation and phase. The
# geometric OPD selects the nearest wavelength branch for mirror composition.
struct _LayeredPupil{W,O,C,A,T}
    wave::W
    order::O
    contexts::C
    amplitude::A
    wavelength_m::T
end

function _prepare_layered_pupil(config, atmosphere, pupil, amplitude)
    isnothing(amplitude) && return nothing
    T = eltype(amplitude)
    order, distances = Atmospheres._layer_order_and_distances(atmosphere, T)
    λ = T(Optics.wavelength(config.source))
    # The exact ground-only limit has no propagation or scintillation.
    if all(iszero, distances)
        return _LayeredPupil(nothing, order, nothing, amplitude, λ)
    end
    model = Atmospheres.LayeredFresnelAtmosphericPropagation(; T)
    wave = Atmospheres._prepare_atmospheric_wave(model, atmosphere, pupil, config.source,
        distances, config.padding, T)
    contexts = Atmospheres._build_layer_contexts(atmosphere, pupil, config.source,
        model, λ, T, size(wave.values, 1))
    return _LayeredPupil(wave, order, contexts, amplitude, λ)
end

_has_drift(::Nothing) = false
_has_drift(layered::_LayeredPupil) = !isnothing(layered.wave)

@inline function _receive_wave!(opd, amplitude, aperture, wave, offset, λ, i, j)
    @inbounds begin
        transmission = aperture[i, j]
        value = wave[i + offset, j + offset]
        amplitude[i, j] = transmission * abs(value)
        # φ/(2π) is known modulo one turn. Select the branch closest to
        # Σ OPDⱼ / λ. The phase of a dark sample is immaterial.
        cycles = angle(value) / oftype(λ, 2π)
        turns = round(opd[i, j] / λ - cycles)
        opd[i, j] = iszero(transmission) ? zero(λ) : λ * (cycles + turns)
    end
    return nothing
end

@kernel function receive_atmosphere_kernel!(opd, amplitude, aperture, wave, offset, λ)
    i, j = @index(Global, NTuple)
    _receive_wave!(opd, amplitude, aperture, wave, offset, λ, i, j)
end

function _receive_atmosphere!(::ScalarCPUStyle, pupil, layered)
    for j in axes(pupil.opd, 2), i in axes(pupil.opd, 1)
        _receive_wave!(pupil.opd, layered.amplitude, pupil.amplitude,
            layered.wave.values, layered.wave.crop_offset, layered.wavelength_m, i, j)
    end
end

function _receive_atmosphere!(style::AcceleratorStyle, pupil, layered)
    launch_kernel_async!(style, receive_atmosphere_kernel!, pupil.opd, layered.amplitude,
        pupil.amplitude, layered.wave.values, layered.wave.crop_offset, layered.wavelength_m;
        ndrange=size(pupil.opd))
end

function _enqueue_layered_pupil!(owner, screens)
    layered = owner.layered
    Atmospheres._enqueue_layered_wave!(layered.wave, layered.order, screens, owner.pupil.opd)
    _receive_atmosphere!(execution_style(owner.pupil.opd), owner.pupil, layered)
    return nothing
end

# Ground-only propagation uses the ordinary OPD calculation verbatim.
_publish_static_aperture!(::Nothing, pupil) = nothing
function _publish_static_aperture!(layered::_LayeredPupil, pupil)
    copyto_backend_async!(layered.amplitude, pupil.amplitude)
    return nothing
end
