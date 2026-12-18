using Test
include("common.jl")
include("basis.jl")
include("fit.jl")
@testset "Calibrated ownership" begin
    X = [1.0 1.0 0; 0 2.0 0; 0 0 3.0; 0 0 1.0]
    p = split_basis(X[:, 1:1], X[:, 2:2], X[:, 3:3])
    @test p.analysis * X ≈ [1 0 0; 0 1 0]
    @test p.reject * X ≈ [0 0 1]
    @test_throws ArgumentError split_basis(X[:, 1:1], X[:, 1:1], X[:, 3:3])
    @test ridge(X, 2).K ≈ (X' * X + svdvals(X)[2]^2 * I) \ X'
    @test truncated_fit(X, 2:3).map ≈ pinv(X)[2:3, :]
    Z = hcat(X, X[:, 1])
    @test truncated_fit(Z, 1:4).retained == 3
    @test truncated_fit(Z, 1:4).map ≈ pinv(Z)
    @test_throws ArgumentError truncated_fit(zero(X), 1:3)
    @test unpack_half(pack_half(X, 10), 10) == X
    @test_throws ArgumentError pack_half(X, 1e6)
    @test_throws MethodError unpack_half(Float32.(X), 1)
    λ, Q = smooth_modes([0 0; 1 0; 1 1; 0 1])
    @test λ ≈ [2, 2, 4]
    @test Q' * Q ≈ I
    @test norm(sum(Q; dims=1)) < 1e-12
    @test_throws ArgumentError smooth_modes([0 0; 0 1; 3 3])
end

include("solvers.jl")
include("replay.jl")
@testset "Reconstruction and bounded replay" begin
    D = [1.0 0; 0 2; 0 1]
    y = [0.2, -0.3, 0.5]
    for λ in (0.0, 0.4)
        scale = inv.(sqrt.(vec(sum(abs2, D; dims=1)) .+ λ^2))
        work = (; r=zero(y), q=zero(y), z=zero(scale), p=zero(scale),
            direction=zero(scale), scale)
        got = cgls!(zero(scale), D, y, λ^2, work, 2)
        @test got ≈ (D' * D + λ^2 * I) \ (D' * y)
    end
    a = zeros(2)
    @test integrate!(a, [1.0 0; 0 -1], [6.0, 2.0]) == (6.0, 1)
    @test a ≈ [-0.2, 0.1]
    @test integrate!(a, [1.0 0; 0 -1], [-1.0, -2.0]) == (2.0, 0)
    @test a ≈ [-0.15, 0.0]
end
