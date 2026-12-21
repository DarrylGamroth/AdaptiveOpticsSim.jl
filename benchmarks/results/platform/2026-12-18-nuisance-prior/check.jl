# Includes the shared acquisition, projection and scoring regression tests.
include("../2026-12-18-nuisance-fit/check.jl")
include("training.jl")
include("regularize.jl")

@testset "Physical projection and window cadence" begin
    P = Matrix{Float64}(I, 6, 6)
    P[1, 5] = 0.8
    X = [fill(10.0, 4, 4); 1 -1 3 -3; 2 2 4 4]
    samples = nuisance_samples(P, P * X, 2)
    @test samples.drift ≈ X[5:6, :]
    @test samples.fixed ≈ [0 0; 2 4]
    @test_throws ArgumentError nuisance_samples(P, P * X, 3)
    @test_throws ErrorException nuisance_samples(hcat(P, P[:, 2])[[1:6; 1], :],
        zeros(7, 4), 2)
    for Z in values(samples)
        C = Z * Z' / size(Z, 2)
        L = prior_factor(Z, :joint)
        @test L * L' ≈ C
        Ld = prior_factor(Z, :diagonal)
        @test Ld * Ld' ≈ Diagonal(C)
    end
    @test_throws ArgumentError prior_factor(X, :other)
    @test_throws ArgumentError prior_factor(fill(NaN, 2, 3), :joint)
    for b in BRANCHES
        sets = mode_sets(b)
        @test length.(getproperty.(sets, :ids)) == [8, 8, 16]
        @test first(sets[1].ids) == (b == :low ? 297 : 25)
        @test first(sets[2].ids) == (b == :low ? 46 : 21)
        @test all(g -> isdisjoint(g.ids, probe_ids), sets)
    end
end

@testset "Regularization touches nuisance modes only" begin
    # y₁ = x + z, y₂ = z with unit read variance and prior variance 4.
    # E[z | y₂] = 4/5 y₂. Free fitting subtracts all of y₂.
    A = reshape([1.0, 0], 2, 1)
    N = reshape([1.0, 1], 2, 1)
    Z = reshape([2.0, -2], 1, 2)
    v = ones(2)
    k = fit_output(A, N, v, 1, Z, :joint).k
    @test k ≈ [1, -0.8]
    @test budget(k, N, v, Z).detector ≈ sqrt(1.64)
    @test budget(k, N, v, Z).total ≈ sqrt(1.8)
    @test fit_output(A, N, v, 1, zero(Z), :joint).k ≈ [1, 0]
    @test fit_output(A, N, v, 1, Z, :free).k ≈ [1, -1]
    @test fit_output(A, N, v / 16, 1, Z, :diagonal).k ≈ [1, -64/65]
    @test fit_output(A, A, v, 1, Z, :joint).k ≈ [1, 0]
end

@testset "Joint map equals generalized least squares" begin
    rng = Xoshiro(292)
    A = randn(rng, 18, 4)
    N = randn(rng, 18, 3)
    v = exp.(randn(rng, 18))
    Z = randn(rng, 3, 30)
    Z[3, :] = Z[1, :] + Z[2, :] # singular second moment
    C = Diagonal(v) + N * (Z * Z' / size(Z, 2)) * N'
    B = C \ A
    reference = B / (A' * B)
    for j in 1:4
        k = fit_output(A, N, v, j, Z, :joint).k
        @test k ≈ reference[:, j]
        @test (A' * k) ≈ Matrix(I, 4, 4)[:, j]
        @test budget(k, N, v, Z).total^2 ≈ dot(k, C * k)
    end
    # Exercise the whole comparison, including the column order used by
    # reconstruction, and independently sample white detector noise.
    maps = Matrix{Float64}[]
    groups = [(name=:base, ids=Int[])]
    base = weighted_rows(A, v, (3, 4)).K
    samples = (; fixed=Z ./ 8, drift=Z)
    fit_set!(devnull, maps, groups, :scc, (name=:order, ids=[3, 4, 5]),
        A, N, v, samples, base)
    @test last(groups).name == :order_joint
    @test last(maps)[:, 2] ≈ reference[:, 4]
    y = sqrt.(v) .* randn(rng, 18, 50_000)
    for K in [base, maps...], j in 1:2
        k = K[:, j]
        @test isapprox(std(vec(k' * y)), sqrt(dot(k, v .* k)); rtol=0.02)
    end
end
