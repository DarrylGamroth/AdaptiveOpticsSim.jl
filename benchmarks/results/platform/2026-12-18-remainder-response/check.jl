using Test
import AdaptiveOpticsSim.Backends as B
include("../2026-12-17-state-calibration/common.jl")
include("../2026-12-18-atmospheric-floor/observe.jl")
include("../2026-12-18-modal-leakage/split.jl")
include("../2026-12-18-modal-leakage/acquire.jl")
include("acquire.jl")
include("response.jl")
include("windows.jl")
include("verify.jl")
pixels(image) = vec(permutedims(image))

@testset "Signed pupils retain the physical flat" begin
    flat = Float32[3 5; -1 2]
    delta = Float32[-2 1; 3 -4]
    for a in SCALES, sign in (1, -1)
        x = scaled_pupil(flat, flat + delta, sign * a)
        @test x == flat + sign * a * delta
        @test eltype(x) == Float32
    end
    @test count(native_sample(seed, r, k)
        for seed in FLOOR_SEEDS, r in 1:ROTATIONS, k in 1:STRATA) == 4
end

@testset "Linear leakage, curvature and nonlinear odd terms" begin
    responses(f) = response_terms([f(s * a) for s in (1, -1), a in SCALES])
    for c in (-5.0, 0.0, 1.25)
        x = responses(t -> c*t)
        @test x.linear == c
        @test iszero(x.full.even) && iszero(x.half.even)
        @test iszero(x.slope_change) && iszero(x.step_change)
        @test iszero(partition_response(x.full, 1, x.linear).nonlinear)
    end
    q = responses(t -> 7t^2)
    @test q.full.even == 7 && q.half.even == 7/4
    @test q.full.odd == q.linear == q.curvature_change == 0
    u = responses(t -> t - 3t^2 + 4t^3 + 8t^4)
    @test u.full.odd == 5 && u.full.even == 5
    @test u.linear == 1 + 4/16^2
    @test u.slope_change == 3
    @test u.step_change == 4*(1/16^2 - 1/8^2)
    @test u.curvature_change == 6
    @test partition_response(u.half, 0.5, u.linear).nonlinear == -0.25 - 2/16^2 + 0.5
end

@testset "Projection preserves camera order and sign" begin
    function readout(t)
        return (; low=[1+2t 50+t^2; 8 5], f=[4+3t 40+t^2; 4 3], u=[8-t 2+2t^2; 2 1])
    end
    pairs = map(a -> (; plus=readout(a), minus=readout(-a)), SCALES)
    K = [1.0 0; 0 1; 0 0; 0 0]
    for (b, c, q) in ((:low, 2, 1), (:scc, 4, -1))
        result = project_pairs(Array, K, readout(0), pairs, b)
        @test size(result.values) == (2, 2, 4)
        for (i, a) in enumerate(SCALES)
            @test result.values[:, :, i] == [c*a -c*a; q*a^2 q*a^2]
        end
    end
end

@testset "Average signed estimates before computing RMS" begin
    mktempdir() do tmp
        for b in ("cpu", "cu", "amd")
            open(joinpath(tmp, "signed-$b.csv"), "w") do io
                println(io, "fixture")
                for seed in FLOOR_SEEDS, r in 1:ROTATIONS, k in 1:STRATA,
                        branch in BRANCHES, m in probe_ids, a in SCALES
                    t = isodd(k) ? 1.0 : -1.0
                    y(s) = t * s + 2s^2
                    println(io, join((seed, r, k, branch, m, a, y(a), y(-a), 0), ','))
                end
            end
        end
        signed_parity(tmp)
        score_windows(tmp)
        summarize_response(tmp)
        rows = read_table(joinpath(tmp, "summary.csv"))
        @test length(rows) == 48
        for row in rows
            a = parse(Float64, row[3])
            @test parse(Float64, row[7]) == (row[4] == "all" ? 0.0 : a)
            @test parse(Float64, row[8]) == 2a^2
        end
    end
end
