using Test
import AdaptiveOpticsSim.Backends as B
include("../2026-12-17-state-calibration/common.jl")
include("../2026-12-18-alternating-probes/protocol.jl")
include("observe.jl")
include("projection.jl")
include("timing.jl")

@testset "No overlaps in sequential schedules" begin
    for b in (:scc, :low), probe in (true, false), row in timing_grid(b, probe)
        (; e, h, d, start, stride, count, control) = row
        @test 1 <= start <= start + (count - 1)*stride + h + d + e - 1 <= SLOT
        if !control
            indices = [start + k*stride + arm*h + sign*d + j
                for k in 0:count-1, arm in 0:Int(b == :scc), sign in 0:Int(probe), j in 0:e-1]
            @test allunique(vec(indices))
        end
    end
end

@testset "Order reversal and exposure placement" begin
    signal(a, b, c) = (; coefficients=repeat(
        reshape([a + b*t + c*t^2 for t in 1:80], 1, :), 4, 1))
    f = (; zero=signal(10, 1, 0), plus=signal(20, 2, 1), minus=signal(10, 2, 1))
    u = (; zero=signal(7, 1, 0), plus=signal(6, 0, 0), minus=signal(1, 0, 0))
    slots = [(; f, u, low=f)]
    nominal = only(r for r in timing_grid(:scc, true)
        if r.e == 20 && r.h == 20 && r.d == 40 && r.sampling == :continuous)
    avg(r) = mean(t -> 2t + t^2, r)
    a = 1 + (avg(1:20) - avg(41:60))/5
    c = 1 + (avg(21:40) - avg(61:80))/5
    result = timing_errors(slots, :scc, true, nominal)
    @test result.forward ≈ fill(a, 4)
    @test result.parts.matched ≈ ones(4)
    @test result.parts.probe ≈ fill((a+c)/2 - 1, 4)
    @test result.parts.chop ≈ zeros(4) atol=1e-12
    @test result.parts.interaction ≈ fill((a-c)/2, 4)
    @test sum(x -> x[1]^2, result.parts) ≈ mean(abs2, (a, 2-a, c, 2-c))
    for r in timing_grid(:scc, false)
        x = timing_errors(slots, :scc, false, r)
        @test x.forward ≈ fill(3-r.h, 4)
        @test x.parts.matched ≈ fill(3, 4)
    end
    for r in timing_grid(:low, true)
        x = timing_errors(slots, :low, true, r)
        @test x.parts.matched ≈ fill(2, 4)
        @test all(iszero, x.parts.chop)
    end
end

@testset "Time reduction equals a weighted pixel fit" begin
    rng = Xoshiro(88)
    designs = [randn(rng, 35, 4) for _ in 1:4]
    variances = [exp.(randn(rng, 35)) for _ in 1:4]
    fit = inverse_blocks(designs, variances)
    X = [randn(rng, 35, 80, 4) for _ in 1:4]
    function slot(i)
        sample(k) = (; coefficients=fit.blocks[i]' * X[i][:,:,k])
        return (; f=(; plus=sample(1), minus=sample(3)), u=(; plus=sample(2), minus=sample(4)))
    end
    slots = slot.(1:4)
    A = reduce(vcat, designs)
    W = Diagonal(inv.(sqrt.(reduce(vcat, variances))))
    # Two full 20 ms cycles per slot, each with alternating 5 ms reads.
    row = only(r for r in timing_grid(:scc, true)
        if r.sampling == :continuous && r.e == 10 && r.h == 10 && r.d == 20)
    y = map(X) do cube
        exposure(j) = vec(mean(cube[:, vcat(10j-9:10j, 40+10j-9:40+10j), j]; dims=2))
        (exposure(1) - exposure(2) - exposure(3) + exposure(4)) ./ 5
    end
    @test timed_estimate(slots, :scc, true, row, false, false) ≈
        (W*A) \ (W*reduce(vcat, y))
end

pixels(x) = vec(permutedims(x))
include("score.jl")
include("verify.jl")

@testset "Flat four-mode response and zero injection" begin
    rng = Xoshiro(172)
    x = [0.1, 0.0, -0.1, 0.0]
    function arm()
        image = fill(12.0, 6, 8)
        J = randn(rng, 48, 4)
        function direction()
            H = randn(rng, 48, 4)
            function setting(p)
                j = J + p * H
                return (; image, J=j, fixed=image .+ permutedims(reshape(j*x, 8, 6)))
            end
            (; plus=setting(2.5), minus=setting(-2.5))
        end
        return (; base=(; image, J), probe=[direction() for _ in 1:4])
    end
    data = NamedTuple{ARMS}(map(_ -> arm(), ARMS))
    base = map(a -> a.base, data)
    calibration = map(a -> a.probe, data)
    fit(b) = build_fit(base, calibration, b, Camera(1.0, 1.0, 1.0, 33000.0))
    fits = (; base, calibration, low=fit(:low), scc=fit(:scc))
    for b in (:scc, :low)
        @test fits[b].check ≈ x
    end
    points = map(1:8) do i
        images = map(data) do a
            cols = repeat(pixels(a.base.image) .+ a.base.J*x, 1, SLOT)
            image(side) = repeat(pixels(a.probe[mod1(i,4)][side].fixed), 1, SLOT)
            (; zero=cols, plus=image(:plus), minus=image(:minus))
        end
        project_slot(Array, fits, images, i)
    end
    zero_signal = map(points[1:4]) do slot
        map(arm -> map(_ -> (; coefficients=zeros(4, SLOT)), arm), slot)
    end
    for b in (:low, :scc), probed in (true, false)
        for row in timing_grid(b, probed)
            got = timing_errors(points[1:4], b, probed, row)
            @test got.forward ≈ x atol=1e-11
            null = timing_errors(zero_signal, b, probed, row)
            @test all(iszero, null.parts) && iszero(null.forward)
        end
    end
    mktempdir() do tmp
        for seed in FLOOR_SEEDS, tile in 1:NTILES, label in ("cpu","amd","cu")
            publish(joinpath(tmp, "points-$label-$seed-$tile.bin"), points[tile])
        end
        for label in ("cpu","amd","cu")
            evaluate_floor(tmp, tmp, label)
        end
        verify_floor(tmp, tmp)
        @test length(readlines(joinpath(tmp, "parity.csv"))) == 4
    end
end
