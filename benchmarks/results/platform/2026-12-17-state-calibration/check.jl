using Test
import AdaptiveOpticsSim.Backends as B
include("common.jl")
pixels(x) = vec(permutedims(x))

@testset "Time-resolved optical derivative" begin
    rng = Xoshiro(123)
    n = 16
    for branch in (:low, :scc)
        matrices = Matrix{Float64}[]
        observations = Vector{Float64}[]
        for start in STARTS
            function source(t0, width, count)
                D = randn(rng, n, 4, count + 4)
                times = t0:t0+count-1
                # Directly synthesize differential pixels before integration.
                function image(i)
                    phase = π * (times[i] - 0.5) / 200
                    a = [0.1, -0.1sin(phase), -0.1, 0.1cos(phase)]
                    return D[:, :, i+4] * a
                end
                y = reduce(vcat, [mean(image(i) for i in t:t+width-1) for t in 1:width:count])
                current = design_block(D, times, width, 0)
                delayed = design_block(D, times, width, 4)
                @test delayed[1:n, 1:4] ≈ mean(D[:, :, i] for i in 1:width)
                @test current != delayed
                return current, y
            end
            if branch == :low
                A, y = source(start, 4, 40)
            else
                F, f = source(start, 20, 20)
                U, u = source(start + 20, 20, 20)
                A, y = F - U, f - u
            end
            push!(matrices, A)
            push!(observations, y)
        end
        A = reduce(vcat, matrices)
        Y = reshape(Float32.(reduce(vcat, observations)), :, 1)
        fit = fit_harmonics(A, branch == :low ? (1:2) : (3:4))
        x, err = estimates(Array, fit.K, Y)
        @test reshape(x, 2, 3) ≈ expected_terms(branch) atol=1e-6
        @test err < 1e-5
        @test_throws ErrorException fit_harmonics(zero(A), 1:2)
    end
end

@testset "Detector units and disjoint chop cycles" begin
    flat = (; low=Float32[4 1; 3 2])
    peak = levels(flat).example
    @test peak ≈ 1e8 * 10^(-0.4) * 0.8 * 0.002 * 0.4
    c = cameras(flat)
    @test c.low.scale * sum(flat.low) == 2500
    @test c.scc.scale == 5c.low.scale
    for q in (16.65, 1000.0, 10_000.0)
        m = moments(q)
        @test m.saturated == 0
        @test m.average ≈ q atol=6sqrt(m.expected / 250_000)
        @test m.variance ≈ m.expected rtol=0.02
    end
    @test moments(50_000.0; samples=100).saturated == 100
    images = [fill(x, 2, 1) for x in Float32[7, 3, 8, 2]]
    @test paired_vector(:scc, images, zero.(images)) == [4, 4, 6, 6]
    @test_throws ArgumentError paired_vector(:scc, images[1:3], zero.(images[1:3]))
    @test average_image(images) == fill(5.0f0, 2, 1)
end

@testset "Independent variances add through chopped exposures" begin
    K = randn(Xoshiro(334), 2, 6)
    model = Camera(2, 3, 4, 1000)
    images = (; base=[Float32[1 2], Float32[3 4]], signal=[Float32[2 4], Float32[6 8]])
    terms = variance_terms(images, :scc, model)
    @test terms.shot == [6, 9]
    @test terms.constant == 19
    @test terms.ceiling ≈ 997/16
    for j in 1:2
        V = K[:, j:2:6]
        cov = V' * Diagonal([25, 28]) * V
        @test noise_budget(K, terms, j).nominal ≈ sqrt(tr(cov))
    end
end
