# Compare the prepared sampling decision and both kernel implementations.
using CUDA, AdaptiveOpticsSim, AdaptiveOpticsSim.WavefrontSensors, Test
CUDA.functional() || error("a CUDA device is required")
CUDA.allowscalar(false)
const WFS = WavefrontSensors

function check_bin!(policy, out, native, expected)
    fill!(out, NaN32)
    WFS._enqueue_pyramid_rate!(policy, (; values=out), native, 64)
    @test isequal(Array(out), expected)
end

function bin_trials!(policy, out, native)
    for _ in 1:200
        WFS._enqueue_pyramid_rate!(policy, (; values=out), native, 64)
    end
end

@testset "Order-preserving Pyramid tile" begin
    # Distinct tiles and a wide dynamic range expose axis swaps, misses and
    # reassociation. A different fold order actually changes this fixture.
    host = Float32[ldexp(Float32(mod(i + 7j, 23)), mod(5i + 3j, 26) - 13)
        for i in 1:256, j in 1:256]
    native = CuArray(host)
    out = CUDA.zeros(Float32, 4, 4)
    expected = zeros(Float32, 4, 4)
    reversed = similar(expected)
    for j in 1:4, i in 1:4
        tile = view(host, (64i - 63):64i, (64j - 63):64j)
        expected[i, j] = foldl(+, transpose(tile); init=0f0)
        reversed[i, j] = foldl(+, tile; init=0f0)
    end
    @test expected != reversed
    @test WFS._pyramid_rate_binning(native, CUDA.zeros(Float32, 8, 8)) === Val(:direct)
    @test WFS._pyramid_rate_binning(CUDA.zeros(Float32, 128, 128), out) === Val(:direct)
    @test WFS._pyramid_rate_binning(CUDA.zeros(Float64, 256, 256),
        CUDA.zeros(Float64, 4, 4)) === Val(:direct)
    selected = WFS._pyramid_rate_binning(native, out)
    @show CUDA.name(CUDA.device()) selected
    for policy in (Val(:direct), Val(:tile64), selected)
        check_bin!(policy, out, native, expected)
        bin_trials!(policy, out, native)
    end
    for repeat in 1:6
        policies = (Val(:direct), Val(:tile64))
        for policy in (isodd(repeat) ? policies : reverse(policies))
            seconds = CUDA.@elapsed bin_trials!(policy, out, native)
            @test isequal(Array(out), expected)
            println((; repeat, policy, us=seconds * 1e6 / 200))
        end
    end
end
