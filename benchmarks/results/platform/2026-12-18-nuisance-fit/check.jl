using Test
import AdaptiveOpticsSim.Backends as B
include("../2026-12-17-state-calibration/common.jl")
include("../2026-12-18-alternating-probes/protocol.jl")
include("../2026-12-18-atmospheric-floor/observe.jl")
include("../2026-12-18-modal-leakage/split.jl")
include("../2026-12-18-modal-leakage/acquire.jl")
const TEST_SKIES = (93, 94, 95, 96)
include("acquire.jl")
include("calibration.jl")
include("fit.jl")
include("recovery.jl")
pixels(x) = vec(permutedims(x))

@testset "Joint fit separates correlated response and pays a noise penalty" begin
    A = [1.0 0.8; 0 0.6; 0 0]
    y = A * [0.1, -0.2]
    v = ones(3)
    base = weighted_rows(A[:, 1:1], v, (1,))
    joint = weighted_rows(A, v, (1,))
    @test only(base.K' * y) ≈ -0.06
    @test only(joint.K' * y) ≈ 0.1
    @test joint.κ ≈ 3
    @test only(joint.noise) ≈ 1 / 0.6
    @test only(base.noise) ≈ 1
    @test_throws ArgumentError weighted_rows(hcat(A, A[:, 2]), v, (1,))
    @test_throws ArgumentError weighted_rows(A, [1, 0, 1], (1,))
    rng = Xoshiro(814)
    C = randn(rng, 75, 8)
    v = exp.(randn(rng, 75))
    W = Diagonal(1 ./ sqrt.(v))
    fit = weighted_rows(C, v, (1, 4))
    z = randn(rng, 75)
    @test fit.K' * z ≈ ((W*C) \ (W*z))[[1, 4]]
    @test fit.noise .^ 2 ≈ diag(fit.K' * Diagonal(v) * fit.K)
end

@testset "Unit-RMS leakage and normalized overlap have distinct rankings" begin
    D = zeros(8, 75)
    D[:, collect(probe_ids)] = Matrix{Float64}(I, 8, 4)
    D[1, 3], D[5, 3] = 5, 12
    D[1, 4], D[6, 4] = 3, 4
    D[3, 5], D[7, 5] = 2, 5
    low = screen_modes(D, ones(8), (1, 2))
    high = screen_modes(D, ones(8), (3, 4))
    @test first(low.by_leakage) == 3
    @test first(low.by_overlap) == 4
    @test first(high.by_leakage) == 5
    @test low.overlap[3] ≈ 5/13
    @test low.overlap[4] ≈ 3/5
    @test iszero(low.overlap[end])
    @test isempty(intersect(low.ids, probe_ids))
    @test length(choices(low)) == 14
    rng = Xoshiro(173)
    X = randn(rng, 125, 75)
    for b in BRANCHES
        groups = choices(screen_modes(X, ones(125), owned(b)))
        ids = shortlist(groups)
        @test ids[1:4] == collect(probe_ids)
        @test allunique(ids)
        fit = branch_fits(X[:, ids], ids, groups, ones(125), b, devnull)
        @test size(fit.K) == (125, 28)
        for (i, group) in pairs(fit.groups)
            cols = [collect(probe_ids); group.ids]
            @test length(unique(cols)) == length(cols)
            y = X[:, cols] * ones(length(cols))
            @test fit.K[:, 2i-1:2i]' * y ≈ ones(2)
        end
    end
end

@testset "Timing, channel signs, variance and scoring" begin
    @test sample_step(2, 1) == 330
    @test count(is_anchor(seed, r, k) for seed in TEST_SKIES, r in 1:2, k in 1:16) == 4
    @test injection(1, :fixed) == [0.1, 0, -0.1, 0]
    @test injection(330, :drift)[2] ≈ -0.1sin(10π * 0.16475)
    @test injection(330, :drift)[4] ≈ 0.1cos(10π * 0.16475)
    @test_throws ArgumentError injection(1, :typo)
    x = error_terms([1, -1], [1.2, -1.0], [0.1, 0.1], [2, 6], true)
    @test x.zero == 0
    @test x.absolute < 1e-28
    @test x.detector == 2
    y = error_terms([1, -1], [1.2, -1.0], [0.1, 0.1], [2, 6], false)
    @test y.absolute ≈ 1.21
    @test y.paired ≈ 0.01
    @test y.expected ≈ 5.21
    shot(x) = (; low=fill(8.0, 1, 1), f=fill(5.0 + 3x, 1, 1), u=fill(4.0 + x, 1, 1))
    data = [(; base=shot(1), fixed=shot(2), drift=shot(3))]
    model = Camera(1, 2, 3, 30000)
    batch = camera_batch(shot(0), data, :scc, model)
    @test batch.y == [2 4 6]
    @test batch.v == [35 39 43]
    out = reconstruct(Array, fill(0.5, 1, 1), batch)
    @test vec(out.x) == [1, 2, 3]
    @test vec(out.variance) == [35,39,43] ./ 4
    @test_throws ErrorException camera_batch(shot(0), data, :scc, Camera(1, 2, 3, 10))
end

include("verify.jl")

@testset "Independent window scoring and native image checks" begin
    mktempdir() do dir
        groups = [(name=:base, ids=Int[])]
        for b in BRANCHES
            publish(joinpath(dir, "fit-$b.bin"), (; groups))
            for seed in TEST_SKIES, r in 1:ROTATIONS
                x = zeros(2, 3, STRATA)
                for k in 1:STRATA, j in 1:2
                    t = sample_step(r, k)
                    truth = injection(t, CASES[j+1])[owned(b)[j]]
                    x[j, 1, k] = (-1)^k
                    x[j, j+1, k] = x[j, 1, k] + truth
                end
                data = (; x, variance=fill(4.0, size(x)))
                publish(joinpath(dir, "result-cpu-$b-$seed-$r.bin"), data)
            end
        end
        recovery_scores(dir, dir)
        summarize_scores(dir)
        rows = read_rows(joinpath(dir, "recovery.csv"))
        @test length(rows) == 4
        @test length(read_rows(joinpath(dir, "trace.csv"))) == 512
        for row in rows
            null, absolute, paired, detector, expected, worst = parse.(Float64, row[6:11])
            fixed = row[4] == "fixed"
            @test null == (fixed ? 0 : 1)
            @test abs(absolute - null) < 1e-12
            @test paired < 1e-12
            @test detector ≈ (fixed ? 0.5 : 2.0)
            @test expected ≈ hypot(absolute, detector)
            @test worst ≈ absolute
        end
    end
    flat = (; low=ones(1, 2))
    sample = (; low=[1.01 1.02])
    both(x) = (; cpu=x, amd=x)
    cases = (; base=flat, fixed=sample, drift=flat)
    fit = (; K=Matrix{Float64}(I, 2, 2), groups=[(name=:base, ids=Int[])])
    result = compare_native(devnull, :low, fit, both(flat), both(cases), (0, 0, 0))
    @test result.amd[:, 2] ≈ [0.01, 0.02]
    wrong = (; cpu=cases, amd=merge(cases, (; fixed=flat)))
    @test_throws AssertionError compare_native(devnull, :low, fit, both(flat), wrong, (0, 0, 0))
end
