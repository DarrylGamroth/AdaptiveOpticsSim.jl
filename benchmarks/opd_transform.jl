# julia --startup-file=no --threads=1 --project=. benchmarks/opd_transform.jl
using AdaptiveOpticsSim
using Statistics

function benchmark_opd(cube, bins)
    n = size(cube, 3)
    σ = 642100.25 .+ (0:(n - 1)) .* 12.5
    window = sinpi.((0:(n - 1)) ./ (n - 1)).^2
    prepare() = Optics.prepare_opd_transform(σ; bins, window)
    f = prepare()
    out = zeros(ComplexF64, size(cube, 1), size(cube, 2), length(bins))
    run() = Optics.transform_opd!(out, f, cube)
    run()
    setup_ms = median([1e3 * @elapsed(prepare()) for _ in 1:10])
    heap_bytes = @allocated run()
    GC.gc()
    ms = [1e3 * @elapsed(run()) for _ in 1:35]
    println((; n, bins=length(bins), setup_ms, median_ms=median(ms), p95_ms=quantile(ms, 0.95),
        heap_bytes, retained_bytes=Base.summarysize(f), output_bytes=sizeof(out)))
    return out
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    for n in (128, 257, 512)
        cube = [cospi(2 * (i + j + 3k) / n) for i in 1:81, j in 1:81, k in 1:n]
        benchmark_opd(cube, 0:(n ÷ 2))
        benchmark_opd(cube, [0, 3, 8])
    end
end
