# Single-source, cell-overlap replay. Keep detector acquisition on the full mosaic.
@inline function pack_cell!(field, ids, amp, opd, phasor, scale, cycles, roi, x, y, k)
    @inbounds id = ids[k]
    value = zero(eltype(field))
    u, v = x - roi ÷ 2, y - roi ÷ 2
    if id != 0 && 1 <= u <= roi && 1 <= v <= roi
        i = ((id - 1) % 16) * roi + u
        j = ((id - 1) ÷ 16) * roi + v
        @inbounds value = scale * amp[i, j] * cispi(cycles * opd[i, j]) * phasor[x, y]
    end
    @inbounds field[x, y, k] = value
    return nothing
end

@inline function mosaic_cell!(mosaic, cube, field, slots, ratio, roi, u, v, id)
    @inbounds slot = slots[id]
    value = iszero(slot) ? zero(ratio) :
        SH._sh_sample_detector_cell(field, slot, u, v, 2roi, roi, ratio)
    i, j = mod1(id, 16), cld(id, 16)
    SH._sh_write_sample!(cube, mosaic, value, i, j, u, v, 16, roi)
end

@kernel function packed!(field, ids, amp, opd, phasor, scale, cycles, roi)
    x, y, k = @index(Global, NTuple)
    pack_cell!(field, ids, amp, opd, phasor, scale, cycles, roi, x, y, k)
end

@kernel function mosaic!(out, cube, field, slots, ratio, roi)
    u, v, k = @index(Global, NTuple)
    mosaic_cell!(out, cube, field, slots, ratio, roi, u, v, k)
end

function batch(ctx, p, compact)
    w = p.workspace
    roi = size(w.sampled_spot_cube, 2)
    @assert size(w.fft_stack) == (2roi, 2roi, 256)
    @assert isnothing(p.plan.pixel_integration)
    valid = vec(Array(p.optics.front_end.layout.valid_mask))
    ids = compact ? findall(valid) : [valid[k] ? k : 0 for k in 1:256]
    slots = zeros(Int, 256)
    for (k, id) in enumerate(ids)
        iszero(id) || (slots[id] = k)
    end
    field = similar(w.fft_stack, 2roi, 2roi, length(ids))
    fft = B.plan_repeated_fft_backend!(field, (1, 2))
    T = eltype(ctx.pupil.opd)
    dx, dy = ctx.pupil.metadata.sampling
    scale = sqrt(T(SH.photon_irradiance(ctx.src)) * T(dx * dy))
    cycles = T(2) / T(SH._sh_front_end_wavelength(p.optics, ctx.pupil))
    return (; p, field, fft, roi, ids=storage(ids), slots=storage(slots), scale, cycles)
end

function pack!(ctx, b)
    (; p, field, roi, ids, scale, cycles) = b
    SH._require_sh_optics_binding(ctx.rate_mosaic, ctx.pupil, p)
    args = (field, ids, ctx.pupil.amplitude, ctx.pupil.opd, p.workspace.phasor,
        scale, cycles, roi)
    if on_cuda
        B.launch_kernel_async!(B.execution_style(field), packed!, args...; ndrange=size(field))
    else
        for k in eachindex(ids), y in 1:2roi, x in 1:2roi
            pack_cell!(args..., x, y, k)
        end
    end
end

function assemble!(ctx, b)
    (; p, field, slots, roi) = b
    w = p.workspace
    args = (ctx.rate_mosaic.values, w.sampled_spot_cube, field, slots, w.sampling_ratio, roi)
    if on_cuda
        B.launch_kernel_async!(B.execution_style(field), mosaic!, args...; ndrange=(roi, roi, 256))
        sync_device()
    else
        for k in eachindex(slots), v in 1:roi, u in 1:roi
            mosaic_cell!(args..., u, v, k)
        end
    end
end
