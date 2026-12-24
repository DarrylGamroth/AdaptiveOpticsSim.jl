# julia --startup-file=no --threads=1 --project=. benchmarks/ghost_response.jl
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using LinearAlgebra, Statistics

function ghost_linearization(n, count; kwargs...)
    λ, dx = 1.55e-6, 25e-6
    q = (0:(n - 1)) ./ n
    u = [(1 + 0.2cospi(4x)) * (1 + 0.3im * sinpi(2y)) for x in q, y in q]
    metadata = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
        sampling=(dx, dx), spectral=MonochromaticChannel(λ))
    mode(k) = [60e-9sinpi(2 * ((1 + k % 6) * x + (2 + k ÷ 6) * y)) for x in q, y in q]
    faces = (Optics.OpticalInterface(), Optics.OpticalInterface(ideal=true, opd_m=0.4 .* mode(0)),
        Optics.OpticalInterface())
    gap = Optics.OpticalLayer(1.5, 0.001)
    screens = [Optics.GhostPerturbation(face=2, opd_m=mode(k)) for k in 0:(count - 2)]
    directions = (screens..., Optics.GhostPerturbation(gap=2, thickness_m=1e-7))
    return Optics.prepare_ghost_response(ElectricField(metadata, u), faces, (gap, gap),
        directions; kwargs...)
end

function action_time!(out, op, x)
    for _ in 1:5
        mul!(out, op, x)
    end
    heap_bytes = @allocated mul!(out, op, x)
    GC.gc()
    times = [1e3 * @elapsed(mul!(out, op, x)) for _ in 1:50]
    return (; median_ms=median(times), p95_ms=quantile(times, 0.95), heap_bytes)
end

function benchmark_ghost_response(n, count; kwargs...)
    prepare() = ghost_linearization(n, count; kwargs...)
    J = prepare()
    x = cos.((1:count) .* 0.23)
    w = sin.((1:(n * n)) .* 0.013)
    v, g = similar(w), similar(x)
    setup_ms = median([1e3 * @elapsed(prepare()) for _ in 1:10])
    jvp = action_time!(v, J, x)
    vjp = action_time!(g, J', w)
    @assert dot(v, w) ≈ dot(g, x)
    println((; n, count, setup_ms, jvp, vjp, retained_bytes=Base.summarysize(J),
        workspace_bytes=Base.summarysize(J.workspace)))
    return v, g, J.plan.reference
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    for (n, count) in ((32, 2), (96, 2), (96, 8), (96, 32), (256, 8))
        benchmark_ghost_response(n, count)
    end
end
