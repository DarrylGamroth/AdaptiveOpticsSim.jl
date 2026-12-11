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

# Scalar rendering materializes one layer. Accelerators sample into registers.
_layer_opd_buffer(::ScalarCPUStyle, values) = similar(values, real(eltype(values)))
_layer_opd_buffer(::AcceleratorStyle, values) = nothing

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
    return _LayeredWave(values, _layer_opd_buffer(execution_style(values), values), transfers,
        plan_fft_backend!(values), plan_ifft_backend!(values),
        T(2) / field.metadata.spectral.wavelength_m, div(n - size(pupil.opd, 1), 2))
end

# Uⱼ⁺ = Uⱼ⁻ exp(i 2π OPDⱼ / λ). Graph consumers also need a geometric
# reference for choosing the phase branch after the final propagation.
@inline function _apply_screen_sample!(wave, opd, reference, offset, scale, first, i, j)
    @inbounds begin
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

function _apply_layer_screen!(::ScalarCPUStyle, wave, screens, idx, reference, first)
    atmosphere, contexts = screens
    render_layer!(wave.phase_opd, atmosphere.layers[idx], contexts[idx])
    for j in axes(wave.values, 2), i in axes(wave.values, 1)
        _apply_screen_sample!(wave.values, wave.phase_opd[i, j], reference,
            wave.crop_offset, wave.opd_to_cycles, first, i, j)
    end
end

# In captured graphs wind updates the sampling origins on the device.
@inline function _layer_samples(replay::_PreparedMovingScreenReplay, idx, n)
    batch = replay.screen_batches[idx]
    return batch, replay.workspace.start_x, replay.workspace.start_y, (idx - 1) * length(batch)
end

# Streamed execution reads the current epoch's offsets. Bind the same kernel
# with one or two scalar origins, accounting for each band's sample pitch.
@inline function _layer_samples(screens::Tuple, idx, n)
    atmosphere, contexts = screens
    layer, ctx = atmosphere.layers[idx], contexts[idx]
    offset_x = layer.state.offset_x - ctx.shift_x
    offset_y = layer.state.offset_y - ctx.shift_y
    opd_scale = _layer_opd_scale(layer, typeof(ctx.footprint_scale))
    samples = map(_layer_screen_bands(layer)) do (screen, ratio)
        m = _screen_period(screen)
        scale = ctx.footprint_scale * ratio
        x, y = _screen_origin(n, m, scale, offset_x * ratio, offset_y * ratio)
        return (band=(screen, scale, opd_scale), x=normalize_start_coordinate(x, m),
            y=normalize_start_coordinate(y, m))
    end
    return map(s -> s.band, samples), map(s -> s.x, samples), map(s -> s.y, samples), 0
end

@kernel function apply_layer_screen_kernel!(wave, screens, start_x, start_y,
    screen_offset::Int, reference, crop_offset, scale, first)
    i, j = @index(Global, NTuple)
    # Sum both bands before forming a single phasor for this physical layer.
    opd = _sample_screen_opd(zero(scale), screens, start_x, start_y, screen_offset, i, j)
    _apply_screen_sample!(wave, opd, reference, crop_offset, scale, first, i, j)
end

function _apply_layer_screen!(style::AcceleratorStyle, wave, screens, idx, reference, first)
    batch, start_x, start_y, offset = _layer_samples(screens, idx, size(wave.values, 1))
    launch_kernel_async!(style, apply_layer_screen_kernel!, wave.values,
        batch, start_x, start_y, offset, reference, wave.crop_offset, wave.opd_to_cycles,
        first; ndrange=size(wave.values))
end

function _enqueue_layered_wave!(wave, order, screens, reference=nothing)
    style = execution_style(wave.values)
    for k in eachindex(order)
        _apply_layer_screen!(style, wave, screens, order[k], reference, k == 1)
        transfer = wave.transfers[k]
        # Uⱼ₊₁⁻ = IFFT(FFT(Uⱼ⁺) exp(−i π λ Δz (fₓ² + fᵧ²))).
        isnothing(transfer) || _enqueue_fresnel!(wave.values, transfer,
            wave.forward, wave.inverse)
    end
    return wave.values
end
