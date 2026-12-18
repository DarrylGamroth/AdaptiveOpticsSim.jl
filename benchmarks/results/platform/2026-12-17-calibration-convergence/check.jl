using LinearAlgebra, Statistics, Random, Test
include("convergence.jl")
include("solvers.jl")

@testset "Fitting precedes ownership" begin
    D = [1.0 1; 0 2; 1 0; 0 0]
    result = fit_branch(D, 2:2, 1e-4)
    @test result.rank == 2
    @test result.K * D ≈ [0.0 1.0]
    @test fit_branch(hcat(D[:, 1], D[:, 1]), 1:2, 1e-4).rank == 1
    y = Float32[5, 6, 2, 0.3]
    expected = [3.0]
    @test result.K * y ≈ expected
    forward = Float32.(D)
    scratch = (; residual=similar(y), p=zeros(Float32, 2), q=similar(y),
        z=zeros(Float32, 2), invnorm=Float32[inv(sqrt(2)), inv(sqrt(5))])
    x = similar(scratch.p)
    @test iterative!(x, forward, y, 2:2, expected, scratch) == 2
    @test x ≈ [2, 3] rtol=1e-5
    G = [1.0 0.25; 0.125 1.0]
    K = fit_branch(D, 1:2, 1e-4).K
    @test sum((G' * G) .* (K * K')) ≈ sum(norm(G * column)^2 for column in eachcol(K))
end

include("whiten.jl")
@testset "Whitened fit matches a small explicit covariance" begin
    D = [1.0 1; 0 2; 1 0; 0 0]
    tail = [3.0 2; 3 0; 7 5; 4 1]
    C = tail * tail' + 0.25I
    F = cholesky(Symmetric(C))
    expected = (F.L \ D) \ (F.L \ Matrix{Float64}(I, 4, 4))
    actual = whitened_fit(D, tail, 0.5, 1:2, 1e-4).K
    @test actual ≈ expected
    @test actual * D ≈ I
end

@testset "Unfitted modes and branch noise" begin
    # First two DM modes have 0.6 correlation. Only the first is fitted.
    # Both produce the same measured signal for the first sensor pixel.
    pupil = sqrt(2) .* [1.0 0.6; 0.0 0.8]
    H = [1.0 1.0; 0.0 0.0]
    D = H[:, 1:1]
    data = (; pupil, full=1e9 .* H, half=1e9 .* H)
    arm = (; label=:test, owned=1:1, pixels=1:2, D, fit_branch(D, 1:1, 1e-4)...)
    s = (; name="trial", recipe=Dict("derivative_tolerance"=>0.05, "reconstruction_tolerance"=>0.05))
    result = assess(s, data, 1, IOBuffer(), (arm,))
    @test result.eligible
    @test result.variance ≈ [0, 0.4^2 + 0.8^2]
    @test result.noise ≈ [0.5, 0.5]
end
