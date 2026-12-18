include("../2026-12-17-weighted-calibration/check.jl")
include("telemetry.jl")
include("pupil.jl")
include("optics.jl")
include("reconstruct.jl")
include("score.jl")

@testset "Pooled gains and piston-free metres" begin
    rng = Xoshiro(567)
    function factor(n, scale)
        w = scale * randn(rng, n, 3)
        t = randn(rng, n, 3)
        return mirror_factor(w, t, -2w + 0.5t)
    end
    @test fit_gains([factor(17, 0.1), factor(19, 4)]) ≈ [-2, 0.5]
    a = ones(3, 3)
    @test_throws ErrorException fit_gains([mirror_factor(a, a, a)])
    support = Bool[1 0; 1 1]
    fields = estimated_pupils(support, [-1.0 2; 1 -1; 0 -1])
    @test fields[1] == Float32[-1e-9 0; 1e-9 0]
    @test fields[2] == Float32[2e-9 0; -1e-9 -1e-9]
end

@testset "Physical phase and chopped integration" begin
    frames = [zeros(Float32, 2, 2) for _ in 1:40]
    a = inputs(frames, 1e-9I(4); offset=phase_offset(79))
    b = inputs(frames, 1e-9I(4); offset=phase_offset(80))
    @test b.fixed == a.fixed
    @test b.drift ≈ -a.drift
    D = (; f=ones(1, 4), u=fill(2.0, 1, 4))
    A = flat_design(D, 80, 1, :scc)
    phase(t) = π * (200 + t - 0.5) / 200
    @test A[1, 1] ≈ -1
    @test A[1, 6] ≈ mean(sin ∘ phase, 1:20) - 2mean(sin ∘ phase, 21:40)
end

@testset "Predicted reference and null" begin
    rng = Xoshiro(422)
    A = randn(rng, 16, 12)
    base = [fill(5f0, 4, 4)]
    pred = [base[1] .- reshape(Float32.(A[:, 1]), 4, 4)']
    data = (; A, estimated=A, base, pred, fixed=base, drift=base)
    camera = Camera(5, 3, 4, 1000)
    models = reconstruct(Array, data, A, :low, camera, 655)
    @test models.paired.projected == models.current.projected
    @test iszero(models.current.projected[:, 1])
    fit = window_fit([models.telemetry], :low, :fixed, 0.02)
    @test fit.clean ≈ 1 atol=1e-5
    @test last(fit.null) == fit.clean
    # Identical science draws cancel even when the reference is changed.
    paired, _ = observations(data, :low, camera, 655)
    single = single_read(data, :low, camera, 655)
    @test single[:, 3] - single[:, 3+TRIALS] ≈ paired[:, 3] - paired[:, 3+TRIALS] atol=2e-6
    same = reconstruct(Array, (; data..., pred=base), A, :low, camera, 655)
    noise(b) = window_fit([b], :low, :fixed, 0.02).variance
    @test 2noise(same.telemetry) ≈ noise(same.current) rtol=1e-6
end

@testset "Widen the same stored projection operands" begin
    rng = Xoshiro(947)
    A = randn(rng, 1000, 12)
    v = exp.(randn(rng, 1000))
    Y = randn(rng, Float32, 1000, 5)
    a = project_reads(Array, A, v, Y, v, v; compare=true)
    _, P = compress_design(A, v, :weighted)
    @test a.telemetry.projected ≈ Float64.(P)' * Float64.(Y) rtol=1e-12
    @test a.telemetry32.projected == Float64.(P' * Y)
    @test a.telemetry.fixed == a.telemetry32.fixed
end
