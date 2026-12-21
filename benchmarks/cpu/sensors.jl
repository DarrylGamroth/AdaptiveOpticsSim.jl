include("budget.jl")
include("../support/revolt_like_hil_common.jl")
const B = AdaptiveOpticsSim.Backends
const SH = AdaptiveOpticsSim.WavefrontSensors
const Atm = AdaptiveOpticsSim.Atmospheres
const storage = Array
const on_cuda = false
include("../support/lenslet_pack.jl")

function propagation(n, layers, stars, points)
    T = Float32
    tel = Telescope(; resolution=n, diameter=8, T)
    screens = [randn(Xoshiro(i+42), T, n+16, n+16) for i in 1:layers]
    function sensor()
        w = PyramidWFS(tel; pupil_samples=16, modulation=T(2), modulation_points=points, T)
        SH.prepare_pyramid_sampling!(w, PupilFunction(tel; T))
        return w
    end
    paths = map(1:stars) do j
        src = Source(; band=:custom, wavelength=T(750e-9), photon_irradiance=T(10j), T)
        pupil = PupilFunction(tel; T)
        w = sensor()
        image = similar(SH.pyramid_propagation_workspace(w).intensity)
        (; src, pupil, w, image, pieces=[similar(pupil.opd) for _ in screens])
    end
    lanes = [sensor() for _ in 1:min(points, budget)]
    outputs = [similar(first(paths).image) for _ in 1:points]
    return (; screens, paths, lanes, outputs, detector=similar(first(paths).image))
end

function project_layers!(path, screens, j, tick, width)
    lanes!(length(screens), width) do _, i
        Atm.extract_shifted_screen!(path.pieces[i], screens[i], Float32(0.23i*tick - 0.07i*j),
            Float32(-0.13i*tick + 0.04i*j), 1f-8 / sqrt(Float32(i)))
    end
    fill!(path.pupil.opd, 0)
    for piece in path.pieces
        path.pupil.opd .+= piece
    end
end

function point!(out, w, pupil, src, k)
    ws = SH.pyramid_propagation_workspace(w)
    mod = SH.pyramid_operating_modulation(w)
    scale, cycles = SH._square_pupil_scales(pupil, src, Float32)
    phase = SH._pupil_phase!(ws, pupil.opd, cycles)
    field = SH._modulated_pupil_field(pupil.amplitude, phase, mod, k, scale)
    active = div(size(ws.focal_field, 1) - size(pupil.opd, 1), 2) .+ axes(pupil.opd, 1)
    @assert w.front_end.phase_mask.psf_centering
    spectrum = SH._pyramid_forward!(ws, field, active, true)
    @. ws.pupil_field = spectrum * ws.pyramid_mask
    B.execute_fft_plan!(ws.pupil_field, ws.ifft_plan)
    @. out = abs2(ws.pupil_field)
end

function render!(plant, path, split)
    (; image, w, pupil, src) = path
    if !split
        SH.pyramid_intensity_core!(image, w, pupil, src)
        return
    end
    lanes!(length(plant.outputs), length(plant.lanes)) do lane, k
        point!(plant.outputs[k], plant.lanes[lane], pupil, src, k)
    end
    fill!(image, 0)
    for output in plant.outputs
        image .+= output
    end
end

function frame!(p, tick, mode)
    lanes!(length(p.paths), mode == :sources ? budget : 1) do _, j
        path = p.paths[j]
        project_layers!(path, p.screens, j, tick, mode == :layers ? budget : 1)
        render!(p, path, mode == :points)
    end
    fill!(p.detector, 0)
    for path in p.paths
        p.detector .+= path.image
    end
    # A single seeded readout follows the complete ordered sum.
    rng = Xoshiro(4200+tick)
    for i in eachindex(p.detector)
        p.detector[i] += 1f-5 * randn(rng, Float32)
    end
    return p.detector
end

function pyramid(io, n, layers, stars, points)
    setup = @elapsed p = propagation(n, layers, stars, points)
    size_B = Base.summarysize(p)
    name = "pyr_$(n)_$(layers)_$(stars)_$points"
    refs = map(1:2) do tick
        frame!(p, tick, :serial)
        (copy(p.detector), [copy(path.pupil.opd) for path in p.paths],
            [copy(path.image) for path in p.paths])
    end
    @test refs[1][1] != refs[2][1]
    @test_throws Exception lanes!(stars, budget) do _, j
        j == 1 && error("missing source")
        frame_path = p.paths[j]
        render!(p, frame_path, false)
    end
    for mode in (:serial, :layers, :sources, :points)
        for tick in (1, 2, 1)
            fill!(p.detector, NaN32)
            foreach(a -> fill!(a, NaN32), p.outputs)
            actual = frame!(p, tick, mode)
            det, opd, images = refs[tick]
            @test actual == det
            for j in eachindex(p.paths)
                @test p.paths[j].pupil.opd == opd[j]
                @test p.paths[j].image == images[j]
                @test sum(images[j]) > 0
            end
        end
        width = min(budget, mode == :serial ? 1 : mode == :layers ? layers :
            mode == :sources ? stars : points)
        measure(() -> frame!(p, 2, mode), io, "$(name)_$mode", width, 1, 1, setup, size_B)
    end
    path = first(p.paths)
    measure(() -> project_layers!(path, p.screens, 1, 2, 1), io, "$(name)_one_sky", 1, 1, 1, setup, size_B)
    measure(() -> render!(p, path, false), io, "$(name)_one_star", 1, 1, 1, setup, size_B)
end

function partition(ctx)
    b = batch(ctx, ctx.optics_plan, false)
    chunks = map(1:budget) do j
        ids = (1+fld(256*(j-1), budget)):fld(256j, budget)
        x = similar(b.field, size(b.field, 1), size(b.field, 2), length(ids))
        (; indices=ids, field=x, fft=B.plan_repeated_fft_backend!(x, (1,2)))
    end
    return (; b, chunks)
end

function lenslets!(ctx, parts, mode)
    if mode == :original
        revolt_like_form_rate!(ctx)
    else
        b = parts.b
        pack!(ctx, b)
        if mode == :partition
            lanes!(length(parts.chunks), budget) do _, i
                chunk = parts.chunks[i]
                target = view(b.field, :, :, chunk.indices)
                copyto!(chunk.field, target)
                B.execute_fft_plan!(chunk.field, chunk.fft)
                copyto!(target, chunk.field)
            end
        else
            B.execute_fft_plan!(b.field, b.fft)
        end
        assemble!(ctx, b)
    end
    return revolt_like_acquire!(ctx)
end

function lenslets(io, roi)
    setup = @elapsed begin
        ctx = build_revolt_like_hil_context(; roi, rng=runtime_rng(42),
            config_dir=joinpath(@__DIR__, "../assets/revolt_like"))
        parts = partition(ctx)
    end
    valid = ctx.optics_plan.optics.front_end.layout.valid_mask
    @test any(valid) && !all(valid)
    for sign in (1,-1)
        for i in eachindex(ctx.pupil.opd)
            ctx.pupil.opd[i] = sign * 1f-8 * sin(0.03i)
        end
        ref = copy(lenslets!(ctx, parts, :original))
        @test all(iszero, ref[.!repeat(valid; inner=(roi,roi))])
        for mode in (:batch, :partition)
            fill!(ctx.rate_mosaic.values, NaN32)
            fill!(ctx.tiled_frame, NaN32)
            actual = lenslets!(ctx, parts, mode)
            @test actual ≈ ref rtol=5f-5
            @test sum(actual) ≈ sum(ref) rtol=5f-5
        end
    end
    for mode in (:original, :batch, :partition)
        measure(() -> lenslets!(ctx, parts, mode), io, "sh_$(roi)_$mode",
            mode == :partition ? budget : 1, 1, 1, setup, Base.summarysize((ctx, parts)))
    end
end

open(ARGS[1], "w") do io
    println(io, header)
    for roi in (8, 22)
        lenslets(io, roi)
    end
    pyramid(io, 64, 1, 1, 3)
    pyramid(io, 128, 5, 3, 7)
end
