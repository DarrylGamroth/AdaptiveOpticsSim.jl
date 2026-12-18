using Test
import AdaptiveOpticsSim.Backends as B
include("../2026-12-17-modal-calibration/common.jl")
include("../2026-12-17-residual-calibration/detector.jl")
include("../2026-12-17-residual-calibration/targets.jl")
include("input.jl")
include("calibrate.jl")
include("recovery.jl")
include("roundtrip.jl")
pixels(x) = vec(permutedims(x))

@testset "OPD injection and temporal integration" begin
    frames = [fill(Float32(2e-8), 2, 2) for _ in 1:320]
    shifted, a = inject(frames, 1e-9I(4))
    @test isempty(intersect(test_tracks, calibration_tracks))
    @test all(x -> all(==(Float32(2e-8)), x), frames)
    for t in (1, 50, 168, 320)
        phase = π * (t - 0.5) / 200
        expected = [0.1, -0.1sin(phase), -0.1, 0.1cos(phase)]
        @test a[:, t] ≈ expected
        @test vec(shifted[t] - frames[t]) * 1e9 ≈ expected atol=3e-6
    end
    targets = temporal_targets(a, 2)
    @test size(targets.low) == (2, 80)
    @test size(targets.scc) == (2, 15)
    @test targets.scc[:, 2] ≈ vec(mean(a[3:4, 21:60]; dims=2))
    @test_throws ArgumentError moving_average(2, 3)
    @test [1 2 3 4] * moving_average(4, 2) == [1.5 2.5 3.5]
end

@testset "Linear optical recovery and chopping sign" begin
    D = randn(Xoshiro(42), 12, 4)
    maps = paired_maps(D, 6)
    # Each state contributes half the signed sensitivity. Use an
    # independent row-major encoder to catch pixel transposition.
    image(v) = Float32[v[1] v[2] v[3]; v[4] v[5] v[6]]
    a = stack(collect(signal((t - 0.5) * 0.0005)) for t in 1:320)
    for branch in (:low, :scc)
        low = branch == :low
        step = low ? 4 : 20
        response = low ? D[1:6, :] : D[7:12, :]
        images = map(step:step:320) do t
            factor = low ? 1.0 : isodd(t ÷ step) ? 0.5 : -0.5
            image(factor .* response * vec(mean(a[:, t-step+1:t]; dims=2)))
        end
        X = differential(branch, images, zero.(images))
        red = reductions(branch, 320)
        y, err = project_pair(Array, maps[branch], X, red)
        truth = temporal_targets(a, 2)[branch]
        @test err < 1e-6
        @test y[:, axes(truth, 2)] ≈ truth atol=1e-6
        @test y[:, last(red.blocks)] ≈ vec(mean(truth; dims=2)) atol=1e-6
        expected = low ? [0.1 0 0; 0 -0.1 0] : [-0.1 0 0; 0 0 0.1]
        @test y[:, end-2:end] ≈ expected atol=1e-6
        @test !isapprox(-y[:, end-2:end], expected; atol=1e-6)
    end
    fft_probe(devnull, Array, 64)
end
