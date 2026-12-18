using Test
import AdaptiveOpticsSim.Backends as B
include("../2026-12-17-state-calibration/common.jl")
include("acquire.jl")
include("projection.jl")
include("estimation.jl")
include("forecast.jl")
include("accumulation.jl")
pixels(x) = vec(permutedims(x))

@testset "Independent static and drift injections" begin
    frames = [fill(2f-8, 2, 2) for _ in 1:400]
    tracks = inputs(frames, 1e-9I(4))
    for t in (1, 100, 400)
        θ = π * (t - 0.5) / 200
        @test vec(tracks.fixed[t] - frames[t]) * 1e9 ≈ [0.1, 0, -0.1, 0] atol=3e-6
        @test vec(tracks.drift[t] - frames[t]) * 1e9 ≈ [0, -0.1sin(θ), 0, 0.1cos(θ)] atol=3e-6
        @test all(==(2f-8), frames[t])
    end
end

@testset "Compressed weighted fit against direct pixel solve" begin
    rng = Xoshiro(80)
    A = randn(rng, 90, 12)
    Y = randn(rng, 90, 2 + 3TRIALS)
    v = exp.(randn(rng, 90))
    @test_throws ArgumentError compress_design(A, zero(v), :weighted)
    @test_throws ArgumentError compress_design(A, v, :unknown)
    for method in ESTIMATORS
        R, P = compress_design(A, v, method)
        q = Float64.(P)
        C = q' * Diagonal(v) * q
        block = (; R, projected=q' * Y, fixed=C, drift=C)
        w = method == :weighted ? Diagonal(1 ./ sqrt.(v)) : I
        for camera in (:low, :scc), kind in (:fixed, :drift)
            t = 0.06
            result = window_fit([block], camera, kind, t)
            j = camera == :low ? 1 : 3
            if kind == :fixed
                weights = pinv(w * A[:, 1:4]) * w
                h = weights[j, :]
            else
                weights = pinv(w * A[:, 5:12]) * w
                h = sinpi(0.6) * weights[j+1, :] + cospi(0.6) * weights[j+5, :]
            end
            @test result.clean ≈ dot(h, Y[:, kind == :fixed ? 1 : 2]) atol=1e-6
            @test result.variance ≈ dot(h, Diagonal(v), h) rtol=1e-5
            @test result.null ≈ Y[:, end-TRIALS+1:end]' * h atol=1e-6
        end
    end
    R, P = compress_design(A, ones(90), :weighted)
    @test P == compress_design(A, ones(90), :equal).P
end

@testset "Time windows and exposure noise" begin
    C = Matrix{Float64}(I, 12, 12)
    Y = zeros(12, 2 + 3TRIALS)
    Y[[1, 3], 1] = [0.10, -0.10]
    Y[[6, 12], 2] = [-0.10, 0.10]
    block = (; R=C, projected=Y, fixed=C, drift=C, err=0.0)
    for camera in (:low, :scc), kind in (:fixed, :drift)
        fit = window_fit(fill(block, 4), camera, kind, 0.08)
        @test fit.clean ≈ fit.target atol=1e-12
        @test fit.variance ≈ 0.25
    end
    model = Camera(2, 3, 4, 1000)
    images = [Float32[1 2], Float32[3 4]]
    @test pixel_variance(images, images, :scc, model) == [23, 25]
    # Data after the current readout must not enter the trailing fit.
    blocks = fill(block, CYCLES)
    blocks[end] = (; block..., projected=100Y)
    io, traces = IOBuffer(), IOBuffer()
    evaluate_windows(io, traces, ("test",), blocks, :low)
    lines = split(chomp(String(take!(traces))), '\n')
    @test length(lines) == length(STATIC_WIDTHS) + 7length(DRIFT_WIDTHS)
    for line in lines
        row = split(line, ',')
        if row[4] != "200"
            @test parse(Float64, row[5]) ≈ parse(Float64, row[6]) atol=1e-10
        end
    end
end

@testset "Conditional static forecast" begin
    @test repeats_needed(0.0, 1.0, 0.5) == 4
    @test repeats_needed(0.25, 1.0, 0.5) == 6
    @test ismissing(repeats_needed(0.5, 1.0, 0.5))
    @test ismissing(repeats_needed(-0.51, 1.0, 0.5))
end

@testset "Sum of independent detector reads" begin
    c = Camera(50.0, 0.73, 23.0, 33_000.0)
    @test_throws ErrorException accumulated_camera(c, 10, 650.0)
    @test_throws ArgumentError accumulated_camera(c, 0, 0.1)
    m = accumulated_camera(c, 100, 1.0)
    @test (m.scale, m.dark, m.read) == (5000.0, 73.0, 230.0)
    x, sat = readout(ones(Float32, 250_000), m, 530002, 1)
    @test sat == 0
    @test mean(x) ≈ 1 atol=0.001
    @test var(x) ≈ (50 + 0.73 + 23^2) / (100 * 50^2) rtol=0.02
end
