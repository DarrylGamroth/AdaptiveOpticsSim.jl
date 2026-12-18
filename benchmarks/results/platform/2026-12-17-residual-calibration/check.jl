using Test
import AdaptiveOpticsSim.Backends as B
include("../2026-12-17-modal-calibration/common.jl")
include("detector.jl")
include("fit.jl")
include("targets.jl")

@testset "Rolling cadence and authority" begin
    C = [Float64(t) * i for i in 1:2, t in 1:80]
    t = temporal_targets(C, 1)
    @test vec(t.low) == collect(2.5:4:78.5)
    @test vec(t.scc) == [41, 81, 121]
    @test chopped([20, 1, 50, 9]) == [19, 49, 41]
    @test_throws ArgumentError temporal_targets(C[:, 1:76], 1)
    @test_throws ArgumentError chopped([1])
end

@testset "Exposure noise" begin
    m = cameras((; low=ones(2, 2)))
    @test m.scc.scale == 5m.low.scale
    image = fill(0.25f0, 224, 224)
    y, saturated = readout(image, m.low, 11, 1)
    @test saturated == 0
    @test y == first(readout(image, m.low, 11, 1))
    @test y != first(readout(image, m.low, 11, 2))
    @test mean(y) ≈ 0.25 atol=0.001
    @test var(y) ≈ (250 + 0.73 + 23^2) / 1000^2 rtol=0.03
    @test last(readout(fill(100.0, 4, 4), m.low, 11, 1)) == 16
    @test minimum(first(readout(zero(image), m.low, 11, 1))) < 0
end

@testset "Dual solution agrees with explicit pixel covariance" begin
    X = [0.0 0.1 0.2; 0.2 0.1 0.9; 0.3 0.6 0.3; 0.1 0.4 0.8]
    Y = [1.0 2.0 3.0; 2.0 2.0 0.0]
    v = [0.001, 0.01, 0.2, 0.05]
    system = training_system([(; clean=X, truth=Y, variance=v)])
    x, y = X .- mean(X; dims=2), Y .- mean(Y; dims=2)
    K = (y * x') / (x * x' + 3 * 0.7 * Diagonal(v))
    fit = regularized_map(system, 0.7)
    @test fit.map' ≈ K rtol=1e-6
    @test predict(Array, fit, Float32.(X)) ≈ K * x .+ mean(Y; dims=2) rtol=1e-6
    @test_throws ArgumentError regularized_map(system, 0.0)
end

include("evaluate.jl")
@testset "Fold isolation, output order and authority" begin
    tracks = map(1:4) do seed
        X = randn(Xoshiro(seed), 10, 8)
        (; seed, clean=X, noisy=X, variance=ones(10), truth=X[1:2, :])
    end
    λ = choose_penalty(IOBuffer(), :low, tracks, (0.001, 1.0, 100.0))
    @test λ == 0.001
    fit = regularized_map(training_system(tracks), λ)
    mktempdir() do dir
        path = joinpath(dir, "regression")
        save_map(path, fit)
        @test load_map(path) == fit
    end
    @test command_check([2.0 2.0 1.0; 0 0 0]).first_failure == 3
    @test command_check([2.0 -2.0; 0 0]).first_failure == 0
    @test command_check([5.0 0.0; -1 0]).first_failure == 1
end

include("feedback.jl")
@testset "Receiver clears a rejected contribution" begin
    a = zeros(2)
    @test admit!(a, [4.0, -1.0], 0.05, 0.2)
    @test a == [-0.2, 0.05]
    @test !admit!(a, [0.1, 0.0], 0.05, 0.2)
    @test iszero(a)
    @test !admit!(a, [NaN, 0.0], 0.05, 0.2)
    @test iszero(a)
end

@testset "Shadow scoring uses the same guard for target and estimate" begin
    sample = (; seed=71, truth=[3.0 3.0; -1 0], saturated=0)
    fit = (; map=Float32[1 0; 0 1], center=zeros(Float32, 2), bias=zeros(Float32, 2))
    io = IOBuffer()
    compare_fit(io, Array, fit, sample, :low, "test", Float32.(sample.truth), I)
    scores = split(strip(String(take!(io))), ',')
    @test length(scores) == 14
    @test scores[10] == scores[13] == "2"
    @test parse(Float64, scores[6]) == 0.0
end

include("response.jl")
@testset "Response fit agrees with explicit covariance" begin
    D = [2.0 1.0; 1.0 3.0; 0.0 0.5]
    A = [0.2 0.1 -0.3; 0.4 0.3 0.1]
    E = [1.0 0.9 1.1; 0.9 1.3 1.0; 1.0 1.0 0.7]
    v = [0.03, 0.06, 0.1]
    P = Diagonal(vec(mean(abs2, A; dims=2)))
    fit = response_map(D, [(; clean=D * A + E, truth=A, variance=v)])
    K = P * D' / (D * P * D' + cov(E; dims=2, corrected=false) + Diagonal(v))
    @test fit.center ≈ vec(mean(E; dims=2))
    @test fit.map' ≈ K rtol=1e-6
    @test iszero(fit.bias)
end
