using Test
import AdaptiveOpticsSim.Backends as B
include("../2026-12-17-state-calibration/common.jl")
include("../2026-12-17-weighted-calibration/acquire.jl")
include("../2026-12-17-weighted-calibration/projection.jl")
include("../2026-12-17-weighted-calibration/estimation.jl")
include("protocol.jl")
include("reduce.jl")
include("score.jl")
pixels(x) = vec(permutedims(x))

@testset "Alternating probes" begin
    @test schedule(:low, 4) == (; mode=1, sign=1, arm=:low)
    @test schedule(:low, 5).sign == -1
    @test schedule(:low, 9).mode == 2
    @test schedule(:low, 81).mode == 3
    @test schedule(:scc, 321).mode == 1
    @test [schedule(:scc, t).arm for t in (20, 21, 41, 61)] == [:f, :u, :f, :u]
    @test [schedule(:scc, t).sign for t in (20, 21, 41, 61)] == [1, 1, -1, -1]
    streams = [probe_stream(seed, b, t, sign, j, trial) for seed in SKIES,
        b in (:low, :scc), t in 1:400, sign in (1, -1), j in 1:3, trial in 1:TRIALS]
    @test allunique(vec(streams))
    # Scalar intensity C + g(p+x)^2. The central difference has slope
    # 2g in x. A time-dependent background leaks with opposite signs.
    value(p, g, x=0) = fill(40 + g * (p+x)^2, 4, 4)
    flat(p, g) = (; image=value(p,g), J=fill(2g*p, 16, 4), fixed=value(p,g,0.1))
    pair(g) = [(; plus=flat(2.5,g), minus=flat(-2.5,g))]
    calibration = (; f=pair(3), u=pair(1), low=pair(2))
    function measurement(p, g, i)
        image(x) = value(p, g, x) .+ i^2
        return (; base=image(0), fixed=image(0.1), drift=image(-0.1))
    end
    model = Camera(1.0, 0, 1, 33000)
    for branch in (:scc, :low)
        gains = branch == :low ? (2,2) : (3,1,3,1)
        reads = [(; plus=measurement(2.5,g,i), minus=measurement(-2.5,g,i))
            for (i,g) in enumerate(gains)]
        f, r = [demodulate(reads, calibration, model, 87, branch, 1, order)
            for order in (1,-1)]
        both = simultaneous(f,r)
        @test all(≈(4.0), both.A[:, 1])
        @test all(≈(0.4), both.Y[:, 1])
        @test all(≈(-0.4), both.Y[:, 2])
        @test all(iszero, both.Y[:, end-1])
        @test all(!iszero, f.Y[:, end-1])
        @test both.fixed ≈ f.fixed / 2
        m = branch == :low ? 4 : 20
        s(i) = mean(t -> sin(10π * (t-0.5) / 2000), (i-1)*m+1:i*m)
        expected = branch == :low ? 2(s(1)+s(2)) : 3(s(1)+s(3))-s(2)-s(4)
        @test both.A[1, 5] ≈ expected
    end
end

@testset "Recovery at the end of the trailing interval" begin
    # A diagonal quadratic response in four separate pixels. Construct
    # the measured exposure integrals independently of the fit matrix.
    for branch in (:low, :scc), order in (1, -1)
        width = branch == :low ? 4 : 20
        span = branch == :low ? 8 : 80
        blocks = map(1:span:400) do first_sample
            A = zeros(4, 12)
            Y = zeros(4, 4 + 3TRIALS)
            for t in first_sample:width:first_sample+span-1
                chop = branch == :scc && isodd((t-1) ÷ 20) ? -1 : 1
                gain = chop == 1 ? 3 : 1
                sign = order * schedule(branch, t).sign
                times = t:t+width-1
                J = Matrix(2sign * 2.5 * gain * I, 4, 4)
                A .+= sign * chop .* design_terms(J, times) ./ 5
                for step in times
                    phase = 10π * (step - 0.5) / 2000
                    for (j, a) in enumerate(([0.1, 0, -0.1, 0], [0, -0.1sin(phase), 0, 0.1cos(phase)]))
                        # Linear order of a quadratic intensity about the probe.
                        response = gain .* ((sign * 2.5 .+ a).^2 .- (sign * 2.5 .- a).^2) ./ 2
                        Y[:, j] .+= sign * chop .* response ./ (5width)
                    end
                end
            end
            (; R=A, projected=Y, fixed=zeros(4, 4), drift=zeros(4, 4))
        end
        for kind in (:fixed, :drift), t in 2:5
            n = 80 ÷ span
            fit = window_fit(blocks[(t-2)*n+1:t*n], branch, kind, 0.04t)
            @test fit.clean ≈ fit.target atol=1e-12
            @test all(iszero, fit.null)
        end
    end
end
