include("support/paired_samples.jl")
include("support/revolt_like_hil_common.jl")
const B = AOS.Backends
const SH = AOS.WavefrontSensors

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

function command!(ctx)
    reset_opd!(ctx.pupil)
    mul!(ctx.extrapolated_command, ctx.extrapolation_backend, ctx.active_command)
    revolt_scatter_active_command!(ctx.dm.state.coefs, ctx.extrapolated_command,
        ctx.active_indices_backend)
end

function mirror!(ctx)
    update_surface!(ctx.dm)
    apply_surface!(ctx.pupil, ctx.dm, DMReplace())
end

stamp!(::Nothing, i) = nothing
stamp!(a::Vector{UInt64}, i) = (a[i] = time_ns())
stamp!(events, i) = CUDA.record(events[i])
interval(a::Vector{UInt64}, i) = (a[i+1] - a[i]) / 1000
interval(events, i) = 1e6 * CUDA.elapsed(events[i], events[i+1])

function replay!(ctx, b, stamps=nothing)
    stamp!(stamps, 1)
    command!(ctx)
    stamp!(stamps, 2)
    mirror!(ctx)
    stamp!(stamps, 3)
    pack!(ctx, b)
    stamp!(stamps, 4)
    B.execute_fft_plan!(b.field, b.fft)
    stamp!(stamps, 5)
    assemble!(ctx, b)
    stamp!(stamps, 6)
    revolt_like_acquire!(ctx)
    stamp!(stamps, 7)
    return ctx.tiled_frame
end

function original!(ctx, p)
    command!(ctx)
    mirror!(ctx)
    form_wfs_optical_products!(ctx.rate_mosaic, ctx.pupil, p)
    return revolt_like_acquire!(ctx)
end

function noisy(ctx, T, seed=79)
    det = Detector(noise=NoiseReadout(T(1)), dark_current=T(7), qe=T(1),
        exposure_duration=T(1), T=T, backend=selector)
    plan = prepare_wfs_acquisition(det, ctx.rate_mosaic, ctx.observation; source=ctx.src)
    rng = on_cuda ? B._prepare_counter_rng(B.compute_device(ctx.tiled_frame), UInt64(seed)) :
        runtime_rng(seed)
    acquire_wfs_observation!(ctx.observation, ctx.rate_mosaic, plan, rng)
    return Array(ctx.tiled_frame)
end

function verify(ctx, b, mask, T)
    roi = b.roi
    active = repeat(mask; inner=(roi, roi))
    error = 0.0
    for sign in (1, -1)
        ctx.active_command .*= sign
        ref = copy(Array(original!(ctx, b.p)))
        rate = copy(Array(ctx.rate_mosaic.values))
        noise = noisy(ctx, T)
        fill!(ctx.rate_mosaic.values, T(NaN))
        fill!(ctx.tiled_frame, T(NaN))
        fill!(b.field, Complex{T}(NaN, NaN))
        actual = Array(replay!(ctx, b))
        observed = Array(ctx.rate_mosaic.values)
        tolerance = T === Float32 ? 5e-5 : 1e-11
        @assert norm(ref) > 0 && all(iszero, observed[.!active])
        @assert isapprox(sum(observed), sum(rate); rtol=tolerance)
        @assert isapprox(observed, rate; rtol=tolerance)
        error = max(error, norm(actual - ref) / norm(ref))
        @assert error < tolerance
        check = noisy(ctx, T)
        @assert isapprox(check, noise; rtol=tolerance)
        @assert check[.!active] == noise[.!active]
        if !all(active)
            @assert mean(check[.!active]) > 5
            @assert std(check[.!active]) > 0.5
            @assert noisy(ctx, T, 80)[.!active] != check[.!active]
        end
    end
    ctx.active_command .*= -1
    return error
end

function profile(ctx, b)
    stamps = on_cuda ? [CUDA.CuEvent() for _ in 1:7] : zeros(UInt64, 7)
    timings = zeros(6, 31)
    for j in 0:31
        replay!(ctx, b, stamps)
        sync_device()
        iszero(j) && continue
        for i in 1:6
            timings[i, j] = interval(stamps, i)
        end
    end
    return vec(median(timings; dims=2))
end

function sweep(io, T, roi)
    build() = build_revolt_like_hil_context(; backend_name=ARGS[1], roi, T,
        config_dir=joinpath(@__DIR__, "assets", "revolt_like"), rng=runtime_rng(31))
    Base.donotdelete(build())
    sync_device()
    start = time_ns()
    ctx = build()
    sync_device()
    plant_us = (time_ns() - start) / 1000
    natural = Array(ctx.optics_plan.optics.front_end.layout.valid_mask)
    previous = nothing
    for (layout, mask) in ((:all, fill(true, 16, 16)), (:pupil, natural),
            (:sparse, [natural[i,j] && (i + 3j) % 7 == 0 for i in 1:16, j in 1:16]))
        SH.set_valid_subapertures!(ctx.wfs, mask)
        if !isnothing(previous)
            rejected = try
                pack!(ctx, previous)
                false
            catch e
                e isa SH.WFSPreparationError || rethrow()
                true
            end
            @assert rejected
        end
        p = prepare_wfs_optics(shack_hartmann_optics(ctx.wfs, ctx.src), ctx.pupil,
            ctx.rate_mosaic)
        @assert Array(p.optics.front_end.layout.valid_mask) == mask
        w = p.workspace
        laser = array_bytes((w.lgs_kernel_fft, w.lgs_fft_stack, w.elongation_kernel))
        group = array_bytes((w.fft_asterism_stack, w.intensity_tmp_stack, w.spot_cube_accum,
            w.amp_scales, w.amp_scales_host, w.opd_to_cycles, w.opd_to_cycles_host))
        base = sum(sizeof(a) for a in (getfield(w, k) for k in fieldnames(typeof(w)))
            if a isa AbstractArray)
        for name in (:full, :compact)
            make() = batch(ctx, p, name == :compact)
            make()
            sync_device()
            start = time_ns()
            b = make()
            sync_device()
            setup = (time_ns() - start) / 1000
            err = verify(ctx, b, mask, T)
            previous = b
            get(ENV, "CHECK_ONLY", "") == "1" && continue
            stages = profile(ctx, b)
            times = samples(() -> replay!(ctx, b), 101)
            original = samples(() -> original!(ctx, p), 101)
            extra = array_bytes((b.ids, b.slots, b.field))
            println(io, join((ARGS[1], T, roi, layout, count(mask), name, plant_us, setup,
                base, laser, group, extra, base + extra, err, original[4], stages..., times...), ','))
            flush(io)
        end
    end
end

open(ARGS[2], "w") do io
    println(io, "backend,type,roi,layout,valid,batch,plant_us,setup_us,workspace_B,lgs_B,group_B,extra_B,live_peak_B,error,original_us,command_us,mirror_us,pack_us,fft_us,assemble_us,detector_us," * sample_names)
    for T in (Float32, Float64), roi in (8, 22)
        sweep(io, T, roi)
    end
end
