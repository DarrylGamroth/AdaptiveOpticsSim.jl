function opd_heap(out, f, cube, recovered)
    Optics.transform_opd!(out, f, cube)
    Optics.reconstruct_spectrum!(recovered, f, out)
    return @allocated begin
        Optics.transform_opd!(out, f, cube)
        Optics.reconstruct_spectrum!(recovered, f, out)
    end
end

@testset "Absolute OPD planes and signed scan inversion" begin
    for n in (31, 32), direction in (-1, 1)
        σ = collect(611123.25 .+ (0:(n - 1)) .* 512)
        direction < 0 && reverse!(σ)
        δ = 1 / (512n)
        wave = 1.2 .* cospi.(2 .* σ .* (3δ) .+ 0.31)
        alt = iseven(n) ? 0.3 .* (-1.0).^(0:(n - 1)) : zeros(n)
        data = [i - j + wave[k] + alt[k] for i in 1:3, j in 1:7, k in 1:n]
        f = Optics.prepare_opd_transform(σ; tile_pixels=8)
        bins = 0:(n ÷ 2)
        @test f.plan.opd_m ≈ bins .* δ
        result = fill(ComplexF64(NaN), 3, 7, length(bins))
        @test Optics.transform_opd!(result, f, data) === result
        @test result[1, 7, 1] ≈ -6
        @test result[2, 2, 4] ≈ 0.6cispi(0.31)
        for k in bins
            direct = sum(data[:, :, c] .* cispi(-2 * σ[c] * k * δ) for c in 1:n) ./ n
            @test result[:, :, k + 1] ≈ direct atol=3e-10
        end
        recovered = fill(NaN, size(data))
        @test Optics.reconstruct_spectrum!(recovered, f, result) ≈ data rtol=2e-14
        @test opd_heap(result, f, data, recovered) == 0
        dc = [i - j for i in 1:3, j in 1:7]
        Optics.reconstruct_spectrum!(recovered, f, result; scan=Optics.FiniteOPDScan(3δ))
        @test recovered ≈ dc .+ zeros(1, 1, n) atol=1e-9
        Optics.reconstruct_spectrum!(recovered, f, result; scan=Optics.HannOPDScan(6δ))
        @test recovered ≈ dc .+ reshape(wave ./ 2, 1, 1, n) atol=1e-9

        # Two unresolved contributions in a single spectral resolution element.
        x = cospi.(2 .* σ .* (2.2δ)) .- 0.7 .* sinpi.(2 .* σ .* (2.4δ))
        win = sinpi.((0:(n - 1)) ./ (n - 1)).^2
        gain = 1 .+ 1e-7 .* σ
        mask = trues(n)
        mask[3] = false
        x[3] = NaN
        for norm in (:sum, :mean)
            selected = Optics.prepare_opd_transform(σ; bins=[3, 2], window=win, gain, mask,
                normalization=norm)
            out = zeros(ComplexF64, 1, 1, 2)
            Optics.transform_opd!(out, selected, reshape(x, 1, 1, :))
            scale = norm == :sum ? 1 : sum(win[mask])
            expected = [sum(x[c] * win[c] * gain[c] * cispi(-2σ[c] * d)
                for c in eachindex(x) if mask[c]) / scale for d in (3δ, 2δ)]
            @test vec(out) ≈ expected atol=1e-10
            truncated = Optics.reconstruct_spectrum!(zeros(1, 1, n), selected, out)
            model = [2scale / n * real(sum(expected[j] * cispi(2s * selected.plan.opd_m[j])
                for j in 1:2)) for s in σ]
            @test vec(truncated) ≈ model atol=1e-10
        end
    end
end

@testset "Channel streaming and sampling admission" begin
    σ = collect(640000.0:125:645000)
    λ = inv.(σ)
    d = 1 / (length(λ) * 125)
    fields = [ones(ComplexF64, 33, 35), fill(0.5im, 33, 35)]
    phase = hcat(zeros(length(λ)), fill(d, length(λ)))
    cube = Optics.prepare_spectral_cube(fields, [λ[1]], λ, phase;
        output=:channel, group_opd_m=phase, line_shape=Optics.HannOPDScan(2d))
    expected = [1.25 - 0.5sinpi(2s * d) for s in σ]
    for c in (12, 2, length(σ))
        fill!(cube.output, NaN)
        @test Optics.synthesize_spectral_channel!(cube, c) ≈ fill(expected[c], 33, 35)
    end
    @test_throws BoundsError Optics.synthesize_spectral_channel!(cube, 0)
    @test_throws ArgumentError Optics.synthesize_spectral_cube!(cube)
    f = Optics.prepare_opd_transform(σ; bins=[0, 1], tile_pixels=1100)
    out = zeros(ComplexF64, 33, 35, 2)
    Optics.transform_opd!(out, f, cube)
    @test out[:, :, 1] ≈ fill(1.25, 33, 35)
    @test out[:, :, 2] ≈ fill(0.25im, 33, 35)
    @test_throws ArgumentError Optics.transform_opd!(out,
        Optics.prepare_opd_transform(reverse(σ); bins=[0, 1]), cube)
    for grid in ([1], [1, 2, 2], [0, 1], [1, 2, 4], [1, NaN], [Inf, 1])
        @test_throws ArgumentError Optics.prepare_opd_transform(grid)
    end
    for options in ((; bins=[-1]), (; bins=[1, 1]), (; bins=[21]), (; mask=falses(41)),
            (; gain=fill(NaN, 41)), (; normalization=:invalid), (; tile_pixels=0))
        @test_throws ArgumentError Optics.prepare_opd_transform(σ; options...)
    end
    @test_throws DimensionMismatch Optics.prepare_opd_transform(σ; window=[1])
    @test_throws DimensionMismatch Optics.transform_opd!(out, f, zeros(33, 35, 40))
end
