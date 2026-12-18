include("../2026-12-18-telemetry-sensitivity/check.jl")
# Use an isolated module because the two studies have different sky sets.
module ReferenceHistoryTests
using Test
import AdaptiveOpticsSim.Backends as B
include("../2026-12-17-state-calibration/common.jl")
include("../2026-12-17-weighted-calibration/acquire.jl")
include("../2026-12-17-weighted-calibration/projection.jl")
include("../2026-12-17-weighted-calibration/estimation.jl")
include("collect.jl")
include("predict.jl")
include("recovery.jl")
pixels(x) = vec(permutedims(x))

@testset "Exposure boundaries and causality" begin
    n = LEAD + SAMPLES * BLOCKS
    r = reshape(collect(1:n), 1, :)
    c = 3r
    for (arm, stop, width) in ((:low, 4, 4), (:f, 20, 20), (:u, 40, 20))
        a = features((; r, c), arm)
        k = LEAD + stop
        mid = k - (width - 1) / 2
        @test first.(a) == (mid, mid - 4, mid - 8, 3mid, 24)
        changed = copy(r)
        changed[:, k+1:end] .= -1
        b = features((; r=changed, c=3changed), arm)
        @test first.(a) == first.(b)
        @test last.(a) != last.(b)
    end
end

@testset "Training-only image regression" begin
    x = reshape(collect(1.0:18.0), 1, :)
    Y = 2 .* x[:, 1:16] .+ 10
    fitted = fit_images((x,), Y' * Y, 2)
    @test Y * fitted.weights ≈ [44.0 46.0] atol=0.02
    @test vec(sum(fitted.weights; dims=1)) ≈ ones(2)
    x[end] = 1e5
    other = fit_images((x,), Y' * Y, 2)
    @test other.penalty == fitted.penalty
    @test other.weights[:, 1] ≈ fitted.weights[:, 1]
    @test Y * fit_images((), Y' * Y, 2).weights == fill(mean(Y), 1, 2)
end

@testset "Zero injection, static and drift with a biased reference" begin
    A = Matrix{Float64}(I, 12, 12)
    image(x) = permutedims(reshape(Float32.(x), 4, 3))
    base = [fill(2f0, 3, 4)]
    fixed = [base[1] + image(A[:, 1] .* 0.10)]
    drift = [base[1] - image(A[:, 6] .* 0.10)]
    pred = [base[1] - image((A[:, 1] + A[:, 6]) .* 0.25)]
    refs = (; mean=pred, current=base, history=base, commands=pred)
    blocks = replay(Array, (; A, base, fixed, drift), refs, :low,
        Camera(10, 1, 2, 1000), 808, devnull, (1, 1, :low))
    for kind in (:fixed, :drift)
        for (m, bias) in ((:matched, 0.0), (:current, 0.0), (:commands, 0.25))
            fit = window_fit([blocks[m]], :low, kind, 0.05)
            @test fit.clean ≈ fit.target + bias atol=1e-6
            @test last(fit.null) ≈ bias atol=1e-6
        end
    end
end
end
