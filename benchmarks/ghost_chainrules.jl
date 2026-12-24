# Run with this checkout and ChainRulesCore loaded from the same environment.
using ChainRulesCore: rrule
include("ghost_response.jl")

function time_optical_rule(f)
    for _ in 1:5
        f()
    end
    heap_bytes = @allocated f()
    GC.gc()
    times = [1e3 * @elapsed(f()) for _ in 1:50]
    return (; median_ms=median(times), p95_ms=quantile(times, 0.95), heap_bytes)
end

function ghost_screen_inputs(n; kwargs...)
    q = (0:(n - 1)) ./ n
    u = [(1 + 0.2cospi(4x)) * (1 + 0.3im * sinpi(2y)) for x in q, y in q]
    metadata = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
        sampling=(25e-6, 25e-6), spectral=MonochromaticChannel(1.55e-6))
    opd = [24e-9sinpi(2 * (x + 2y)) for x in q, y in q]
    face = Optics.OpticalInterface()
    faces = (face, Optics.OpticalInterface(ideal=true, opd_m=opd), face)
    gap = Optics.OpticalLayer(1.5, 0.001)
    model = Optics.prepare_ghost_paths(ElectricField(metadata, u), faces, (gap, gap); kwargs...)
    seed = reshape(cis.(0.03 .* (0:(n^2 - 1))), n, n)
    return model, u, (nothing, opd, nothing), seed
end

function benchmark_field_pullback(n)
    model, u, screens, seed = ghost_screen_inputs(n)
    record() = rrule(Optics.ghost_field, model, u, screens)
    output, pullback = record()
    _, _, du, ds = pullback(seed)
    forward = time_optical_rule(record)
    reverse = time_optical_rule(() -> pullback(seed))
    println((; n, forward, reverse, retained_bytes=Base.summarysize(pullback)))
    return output, du, ds[2]
end

function benchmark_response_pullback(n, count)
    J = ghost_linearization(n, count)
    x = cos.((1:count) .* 0.23)
    w = sin.((1:(n * n)) .* 0.013)
    _, pullback = rrule(*, J, x)
    @assert last(pullback(w)) ≈ J' * w
    prepared = action_time!(similar(x), J', w)
    rule = time_optical_rule(() -> pullback(w))
    println((; n, count, prepared, rule))
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    for n in (32, 96, 256)
        benchmark_field_pullback(n)
    end
    for count in (2, 8, 32)
        benchmark_response_pullback(96, count)
    end
end
