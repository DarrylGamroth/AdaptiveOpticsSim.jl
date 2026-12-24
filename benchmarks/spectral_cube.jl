# Run with julia --startup-file=no --threads=1 --project=. benchmarks/spectral_cube.jl
using AdaptiveOpticsSim
using Statistics

function benchmark_cube(T, side, line_shape)
    anchors = [1.55e-6 * (1 + 0.005cospi((2i - 1) / 14)) for i in 1:7]
    wavelengths = collect(range(1.5425e-6, 1.5575e-6; length=25))
    delays = [0.0, 0.0009, 0.0031, 0.040, 0.0409, 0.0431, 0.044]
    phase = repeat(transpose(delays), length(wavelengths), 1)
    fields = [Complex{T}[cispi((i - j) * λ / 1.55e-6 / side) / k^2
        for i in 1:side, j in 1:side] for k in eachindex(delays) for λ in anchors]
    group = isnothing(line_shape) ? nothing : phase
    build() = Optics.prepare_spectral_cube(fields, anchors, wavelengths, phase;
        line_shape, group_opd_m=group)
    owner = build()
    setup_ms = median([1e3 * @elapsed(build()) for _ in 1:20])
    run() = Optics.synthesize_spectral_cube!(owner)
    for _ in 1:5
        run()
    end
    heap_bytes = @allocated run()
    @assert all(isfinite, owner.output)
    GC.gc()
    times = [1e3 * @elapsed(run()) for _ in 1:100]
    println((; T, side, line_shape, setup_ms, median_ms=median(times),
        p95_ms=quantile(times, 0.95), heap_bytes,
        scratch_bytes=Base.summarysize(owner.workspace), output_bytes=sizeof(owner.output)))
end

for T in (Float32, Float64)
    for shape in (nothing, Optics.RectangularWavenumberChannel(500),
            Optics.FiniteOPDScan(0.0025))
        benchmark_cube(T, 81, shape)
    end
end
