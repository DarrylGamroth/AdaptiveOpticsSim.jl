function cube_allocations(owner)
    Optics.synthesize_spectral_cube!(owner)
    return @allocated Optics.synthesize_spectral_cube!(owner)
end

@testset "Resolved optical spectra" begin
    for T in (Float32, Float64)
        # A quadratic in wavenumber is reproduced from three shuffled anchors.
        # The asymmetric field spans a full tile and a short final tile.
        anchors = 1 ./ [8e5, 6e5, 7e5]
        wavelengths = 1 ./ [7e5, 6.25e5, 7.75e5, 8e5]
        amp = reshape(collect(range(T(0.1), T(1), length=33 * 37)), 33, 37)
        polynomial(x) = complex(1 + x, 1 - 2x^2)
        fields = [amp .* Complex{T}(polynomial(1e-5 / λ - 7)) for λ in anchors]
        # A second, constant, imaginary path. A positive quarter-wave delay
        # rotates +i/2 to −1/2. Reversing the phase sign would brighten the image.
        append!(fields, [fill(Complex{T}(0, 0.5), size(amp)) for _ in anchors])
        phase = hcat(zeros(4), wavelengths ./ 4)
        group = hcat(zeros(4), fill(1 / 1024, 4))
        for (shape, visibility) in ((nothing, 1.0),
                (Optics.RectangularWavenumberChannel(512), 2 / π),
                (Optics.FiniteOPDScan(1 / 1024), 0.0))
            output = fill(T(NaN), 33, 37, 4)
            delays = isnothing(shape) ? nothing : copy(group)
            owner = Optics.prepare_spectral_cube(fields, anchors, wavelengths, phase;
                line_shape=shape, group_opd_m=delays, output)
            isnothing(delays) || fill!(delays, NaN)
            @test @inferred(Optics.synthesize_spectral_cube!(owner)) === output
            for (c, λ) in enumerate(wavelengths)
                main = amp .* polynomial(1e-5 / λ - 7)
                expected = abs2.(main) .+ 0.25 .- visibility .* real.(main)
                @test output[:, :, c] ≈ expected rtol=20eps(T)
            end
            if !coverage_instrumented()
                @test cube_allocations(owner) == 0
            end
        end
        # A finite scan excludes the outer pair exactly at the cutoff.
        # The two surviving cross terms contribute −2 each to three unit powers.
        d = 1 / 1024
        group = [0.0 d 2d]
        paths = [fill(Complex{T}(a), 2, 3) for a in (1, -1, 1)]
        phase = zeros(1, 3)
        owner = Optics.prepare_spectral_cube(paths, [1e-6], [1e-6], phase;
            group_opd_m=group, line_shape=Optics.FiniteOPDScan(2d))
        fill!(phase, NaN)
        fill!(group, NaN)
        signed = Optics.synthesize_spectral_cube!(owner)
        @test eltype(signed) === T
        @test all(==(-1), signed)
        fill!(signed, NaN)
        paths[2] .= 0
        @test all(==(2), Optics.synthesize_spectral_cube!(owner))
        paths[2] = fill(Complex{T}(10), 2, 3)
        @test all(==(2), Optics.synthesize_spectral_cube!(owner))
        # The photon integration interface must keep rejecting this window.
        @test_throws InvalidConfiguration Optics.prepare_spectral_synthesis(paths,
            ones(T, 1, 1), ones(Complex{T}, 1, 3), [Complex{T}[1 1 0; 1 1 1; 0 1 1]],
            SpectralBundle(T[1e-6], T[1]; T))
    end
end

@testset "Spectral cube admission" begin
    a = ones(ComplexF64, 3, 2)
    waves = [1e-6]
    opd = zeros(1, 1)
    prepare = Optics.prepare_spectral_cube
    for bad in (0, -1, Inf, NaN)
        @test_throws InvalidConfiguration Optics.FiniteOPDScan(bad)
        @test_throws InvalidConfiguration Optics.RectangularWavenumberChannel(bad)
        @test_throws InvalidConfiguration prepare([a], [bad], waves, opd)
        @test_throws InvalidConfiguration prepare([a], waves, [bad], opd)
    end
    @test_throws InvalidConfiguration prepare([a, copy(a)], repeat(waves, 2), waves, opd)
    @test_throws InvalidConfiguration prepare([a], waves, waves, fill(Inf, 1, 1))
    @test_throws InvalidConfiguration prepare([a], waves, waves, opd; group_opd_m=opd)
    @test_throws InvalidConfiguration prepare([a], waves, waves, opd;
        line_shape=Optics.FiniteOPDScan(1))
    @test_throws InvalidConfiguration prepare([a], waves, waves, opd;
        line_shape=Optics.FiniteOPDScan(1), group_opd_m=fill(NaN, 1, 1))
    @test_throws DimensionMismatchError prepare([a], waves, waves, opd;
        line_shape=Optics.FiniteOPDScan(1), group_opd_m=zeros(2, 1))
    @test_throws DimensionMismatchError prepare([a], waves, waves, zeros(1, 2))
    @test_throws DimensionMismatchError prepare([a], waves, waves, opd; output=zeros(2, 3, 1))
    @test_throws DimensionMismatchError prepare([a], [1e-6, 2e-6], waves, opd)
    @test_throws InvalidConfiguration prepare([a, a], waves, waves, zeros(1, 2))
    @test_throws InvalidConfiguration prepare([a], waves, waves, opd;
        output=reshape(view(reinterpret(Float64, a), 1:3, :), 3, 2, 1))
    @test_throws InvalidConfiguration prepare([a, copy(a)], waves, waves, [0.0 floatmax(Float64)])
    @test_throws InvalidConfiguration prepare([a, copy(a)], waves, waves, zeros(1, 2);
        line_shape=Optics.RectangularWavenumberChannel(2), group_opd_m=[0.0 floatmax(Float64)])
    @test_throws InvalidConfiguration prepare([SpectralSynthesisForeignMatrix(a)], waves, waves, opd)
end

@testset "Spectral cube views and repeated samples" begin
    storage = fill(ComplexF64(NaN), 4, 5)
    field = view(storage, 2:2:4, 2:4)
    field .= [1 2 3; 4 5 6]
    parent_cube = fill(NaN, 4, 3, 3)
    output = view(parent_cube, 1:2:4, :, :)
    owner = Optics.prepare_spectral_cube([field], [1e-6], range(1e-6, 2e-6; length=3),
        zeros(3, 1); output)
    @test Optics.synthesize_spectral_cube!(owner) === output
    @test all(image == abs2.(field) for image in eachslice(output; dims=3))
    @test all(isnan, view(parent_cube, 2:2:4, :, :))
    if !coverage_instrumented()
        @test cube_allocations(owner) == 0
    end
end
