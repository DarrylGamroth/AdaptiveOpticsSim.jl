# julia --startup-file=no --threads=1 --project=. benchmarks/ghost_paths.jl
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using Statistics

function two_plates(λ; max_bounces=2, min_power=0.0)
    n = 96
    dx = 25e-6
    v = ((0:(n - 1)) .- n ÷ 2) ./ n
    u = [exp(-51 * (x^2 + y^2)) * cispi(2 * (3x - y)) * (1 + 0.16im * cospi(14y))
        for y in v, x in v]
    meta = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
        sampling=(dx, dx), spectral=MonochromaticChannel(λ))
    cd = (1.03961212, 0.00600069867, 0.231792344, 0.0200179144, 1.01046945, 103.560653)
    bk7 = Optics.SellmeierGlass(Dict{String,Union{Int,typeof(cd)}}("formula" => 2, "CD" => cd))
    gaps = (Optics.OpticalLayer(bk7, 0.002), Optics.OpticalLayer(1, 0.003),
        Optics.OpticalLayer(1.45, 0.001))
    faces = ntuple(_ -> Optics.OpticalInterface(), 4)
    return Optics.prepare_ghost_paths(ElectricField(meta, u), faces, gaps; max_bounces, min_power)
end

function benchmark_ghosts()
    λ = 1060e-9
    reference = two_plates(λ; max_bounces=8)
    full = Optics.propagate_ghost_paths!(reference)
    direct_peak = maximum(abs2, first(reference.envelopes))
    println((; reference_paths=length(reference.envelopes), direct_peak))
    for (max_bounces, min_power) in ((4, 0.0), (4, 1e-5), (2, 0.0), (2, 0.0012), (0, 0.0))
        build() = two_plates(λ; max_bounces, min_power)
        owner = build()
        setup_ms = median([1e3 * @elapsed(build()) for _ in 1:10])
        run() = Optics.propagate_ghost_paths!(owner)
        for _ in 1:5
            run()
        end
        heap_bytes = @allocated run()
        GC.gc()
        times = [1e3 * @elapsed(run()) for _ in 1:100]
        contrast_error = maximum(abs, full .- owner.image) / direct_peak
        println((; max_bounces, min_power, paths=length(owner.envelopes), owner.plan.search,
            setup_ms, median_ms=median(times), p95_ms=quantile(times, 0.95),
            heap_bytes, retained_bytes=Base.summarysize(owner), contrast_error))
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && benchmark_ghosts()
