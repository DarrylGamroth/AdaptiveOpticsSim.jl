# julia --startup-file=no --threads=1 --project=. benchmarks/ghost_response.jl
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using LinearAlgebra, Statistics

function ghost_linearization(n)
    λ, dx = 1.55e-6, 25e-6
    q = (0:(n - 1)) ./ n
    u = [(1 + 0.2cospi(4x)) * (1 + 0.3im * sinpi(2y)) for x in q, y in q]
    metadata = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
        sampling=(dx, dx), spectral=MonochromaticChannel(λ))
    mode = [60e-9sinpi(2 * (x + 2y)) for x in q, y in q]
    faces = (Optics.OpticalInterface(), Optics.OpticalInterface(ideal=true, opd_m=0.4 .* mode),
        Optics.OpticalInterface())
    gap = Optics.OpticalLayer(1.5, 0.001)
    directions = (Optics.GhostPerturbation(face=2, opd_m=mode),
        Optics.GhostPerturbation(gap=2, thickness_m=1e-7))
    return Optics.prepare_ghost_response(ElectricField(metadata, u), faces, (gap, gap), directions)
end

function benchmark_ghost_response(n)
    J = ghost_linearization(n)
    x = [0.3, -0.2]
    w = sin.((1:(n * n)) .* 0.013)
    v = similar(w)
    g = similar(x)
    iteration() = (mul!(v, J, x); mul!(g, J', w))
    iteration()
    @assert dot(v, w) ≈ dot(g, x)
    heap_bytes = @allocated iteration()
    setup_ms = median([1e3 * @elapsed(ghost_linearization(n)) for _ in 1:10])
    GC.gc()
    times = [1e3 * @elapsed(iteration()) for _ in 1:50]
    println((; n, setup_ms, heap_bytes, median_ms=median(times), p95_ms=quantile(times, 0.95),
        retained_bytes=Base.summarysize(J), workspace_bytes=Base.summarysize(J.workspace)))
    return v, g
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    for n in (32, 96)
        benchmark_ghost_response(n)
    end
end
