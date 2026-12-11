# The source illuminates the entire periodic screen. The telescope is at
# the receiver, after the last drift. A focal-plane centering ramp during
# a drift would act as a real tilt and translate the scintillation pattern.
struct _LayeredWave{C,R,V,F,I,T}
    values::C
    phase_opd::R
    transfers::V
    forward::F
    inverse::I
    opd_to_cycles::T
    crop_offset::Int
end

function _prepare_layered_wave(field, pupil, distances, model)
    values = field.values
    T = real(eltype(values))
    n = size(values, 1)
    transfers = FixedSizeVectorDefault{Union{Nothing,typeof(values)}}(undef, length(distances))
    for k in eachindex(distances)
        dz = distances[k]
        if iszero(dz)
            transfers[k] = nothing
        else
            transfer = _fresnel_plan(field, dz, field.metadata.kind).transfer
            # Optional rectangular passband as a fraction of each axis' Nyquist frequency.
            if model.band_limit_factor < one(T)
                limit = model.band_limit_factor * T(n) / 2
                bins = [min(i, n - i) <= limit for i in 0:(n - 1)]
                keep = copyto!(similar(values, Bool, n), bins)
                transfer .*= keep .* transpose(keep)
            end
            transfers[k] = transfer
        end
    end
    return _LayeredWave(values, similar(values, T), transfers,
        plan_fft_backend!(values), plan_ifft_backend!(values),
        T(2) / field.metadata.spectral.wavelength_m, div(n - size(pupil.opd, 1), 2))
end

# A captured graph gets its time-varying coordinates from device memory.
# Streamed and CPU executions use the offsets of the current validated epoch.
@inline function _sample_layer!(opd, screens::Tuple, idx)
    atmosphere, contexts = screens
    render_layer!(opd, atmosphere.layers[idx], contexts[idx])
    return nothing
end

@inline function _sample_layer!(opd, replay::_PreparedMovingScreenReplay, idx)
    batch = replay.screen_batches[idx]
    _enqueue_screen_sample!(execution_style(opd), opd, replay, batch,
        (idx - 1) * length(batch), nothing, true)
    return nothing
end

# Uⱼ⁺ = Uⱼ⁻ exp(i 2π OPDⱼ / λ). Graph consumers also need a geometric
# reference for choosing the phase branch after the final propagation.
@inline function _apply_screen_sample!(wave, screen, reference, offset, scale, first, i, j)
    @inbounds begin
        opd = screen[i, j]
        phase = cispi(scale * opd)
        wave[i, j] = first ? phase : wave[i, j] * phase
        if reference !== nothing
            x, y = i - offset, j - offset
            if 1 <= x <= size(reference, 1) && 1 <= y <= size(reference, 2)
                reference[x, y] = first ? opd : reference[x, y] + opd
            end
        end
    end
    return nothing
end

@kernel function apply_layer_screen_kernel!(wave, screen, reference, offset, scale, first)
    i, j = @index(Global, NTuple)
    _apply_screen_sample!(wave, screen, reference, offset, scale, first, i, j)
end

function _apply_layer_screen!(::ScalarCPUStyle, wave, reference, first)
    for j in axes(wave.values, 2), i in axes(wave.values, 1)
        _apply_screen_sample!(wave.values, wave.phase_opd, reference,
            wave.crop_offset, wave.opd_to_cycles, first, i, j)
    end
end

function _apply_layer_screen!(style::AcceleratorStyle, wave, reference, first)
    launch_kernel_async!(style, apply_layer_screen_kernel!, wave.values, wave.phase_opd,
        reference, wave.crop_offset, wave.opd_to_cycles, first; ndrange=size(wave.values))
end

function _enqueue_layered_wave!(wave, order, screens, reference=nothing)
    style = execution_style(wave.values)
    for k in eachindex(order)
        _sample_layer!(wave.phase_opd, screens, order[k])
        _apply_layer_screen!(style, wave, reference, k == 1)
        transfer = wave.transfers[k]
        # Uⱼ₊₁⁻ = IFFT(FFT(Uⱼ⁺) exp(−i π λ Δz (fₓ² + fᵧ²))).
        isnothing(transfer) || _enqueue_fresnel!(wave.values, transfer,
            wave.forward, wave.inverse)
    end
    return wave.values
end
