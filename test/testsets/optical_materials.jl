@testset "Optical materials, path differences and film phase" begin
    # SCHOTT N-BK7 data sheet. Six AGF CD entries in alternating B,C order.
    cd = [1.03961212, 0.00600069867, 0.231792344, 0.0200179144, 1.01046945, 103.560653]
    record = Dict{String,Union{Int,Vector{Float64}}}(
        "formula" => 2, "CD" => cd, "LD" => [0.3, 2.5])
    glass = Optics.SellmeierGlass(record)
    @test Optics.material_indices(glass, 1060e-9).phase ≈ 1.50669 atol=5e-6
    @test_throws ArgumentError Optics.SellmeierGlass(record; temperature_c=35)
    # Synthetic TD exercises both wavelength-dependent terms.
    record["TD"] = [1e-6, 2e-8, -3e-11, 5e-7, -1e-9, 0.19, 20.0]
    for temp in (-10, 20, 35), λ in (405e-9, 632.8e-9, 1550e-9)
        medium = Optics.SellmeierGlass(record; temperature_c=temp)
        indices = Optics.material_indices(medium, λ)
        n(w) = Optics.Zemax.refractive_index(record, w * 1e6, temp)
        h = λ * 1e-5
        @test indices.phase ≈ n(λ) rtol=2e-15
        @test indices.group ≈ n(λ) - λ * (n(λ + h) - n(λ - h)) / (2h) rtol=4e-11
    end
    λ = 550e-9
    n = Optics.material_indices(glass, λ)
    layers = (Optics.OpticalLayer(1, 1e14), Optics.OpticalLayer(glass, 0.002))
    delay = Optics.optical_path_delays(layers, λ; passes=(1, 3), reference_passes=(1, 1))
    @test delay.phase_m ≈ 0.004 * n.phase
    @test delay.group_m ≈ 0.004 * n.group
    @test delay.reduced_m ≈ 0.004 / n.phase
    @test Optics.optical_path_delays(layers, λ; passes=(0, 1), reference_passes=(0, 3)).phase_m ==
        -delay.phase_m
    @test_throws DimensionMismatch Optics.optical_path_delays(layers, λ; passes=(1,))
    @test_throws ArgumentError Optics.optical_path_delays(layers, λ; passes=(1, -1))
    @test_throws ArgumentError Optics.OpticalLayer(1, -1)
    @test_throws ArgumentError Optics.material_indices(glass, 3e-6)
    @test_throws ArgumentError Optics.material_indices(Inf, λ)
    @test_throws ArgumentError Optics.material_indices(glass, 0)

    bare = Optics.coating_coefficients(1, 1.5, (), λ)
    @test bare.r ≈ -0.2
    @test bare.t ≈ sqrt(0.96)
    film = Optics.OpticalLayer(1.38, λ / (4 * 1.38))
    quarter = Optics.coating_coefficients(1, 1.5, (film,), λ)
    @test quarter.r ≈ (1.5 - 1.38^2) / (1.5 + 1.38^2)
    @test quarter.t ≈ im * sqrt(1 - abs2(quarter.r))
    films = [film, Optics.OpticalLayer(glass, 112e-9)]
    for stack in ((), (film,), films), w in (λ, 814e-9, 1.65e-6)
        a = Optics.coating_coefficients(1, 1.7, stack, w)
        b = Optics.coating_coefficients(1, 1.7, stack, w; reverse=true)
        @test abs2(a.r) + abs2(a.t) ≈ 1 atol=2e-15
        @test abs2(b.r) + abs2(b.t) ≈ 1 atol=2e-15
        @test a.t ≈ b.t atol=1e-15
        @test conj(a.r) * b.t + conj(a.t) * b.r ≈ 0 atol=1e-15
    end
end
