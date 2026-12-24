# Run in a dedicated Julia process before any application creates plans.
using AdaptiveOpticsSim, LinearAlgebra, Test
using AdaptiveOpticsSim.Optics

function check_transform(T)
    field = zeros(T, 512, 512)
    forward = Backends.plan_fft_backend!(field)
    inverse = Backends.plan_ifft_backend!(field)
    # An impulse shifted halfway down the first axis alternates the sign
    # along that axis only. This also checks inverse normalization.
    field[257, 1] = 1
    original = copy(field)
    expected = T[isodd(i) ? 1 : -1 for i in axes(field, 1), j in axes(field, 2)]
    mul!(field, forward, field)
    @test field ≈ expected
    mul!(field, inverse, field)
    @test field ≈ original
    @test iszero(@allocated mul!(field, forward, field))
    @test iszero(@allocated mul!(field, inverse, field))
    @test field ≈ original
    return () -> begin
        for _ in 1:8
            mul!(field, forward, field)
            mul!(field, inverse, field)
        end
        field ≈ original
    end
end

@testset "Native threaded FFT execution" begin
    @test Backends.fftw_threading() === :default
    @test_throws ArgumentError Backends.configure_fftw_threading!(:invalid)
    @test Backends.configure_fftw_threading!(:native) === :native
    @test Backends.fftw_threading() === :native
    Backends.set_fft_provider_threads!(2)
    @test Backends.FFTW.get_num_threads() == 2
    first_run = check_transform(ComplexF32)
    second_run = check_transform(ComplexF32)
    check_transform(ComplexF64)
    @test Backends.configure_fftw_threading!(:native) === :native
    @test_throws ArgumentError Backends.configure_fftw_threading!(:default)
    a = Threads.@spawn first_run()
    b = Threads.@spawn second_run()
    @test fetch(a)
    @test fetch(b)
end

@testset "Threaded single-mode Fresnel adjoint" begin
    n, dx, λ, distance = 256, 25e-6, 1.55e-6, 0.001
    wave = [cispi(2 * (11i - 5j) / n) for i in 1:n, j in 1:n]
    slope = -π * λ * (11^2 + 5^2) / (n * dx)^2
    ideal = Optics.OpticalInterface(ideal=true)
    gaps = (Optics.OpticalLayer(1, distance),)
    modes = (Optics.GhostPerturbation(gap=1, thickness_m=distance),)
    Backends.set_fft_provider_threads!(1)
    for T in (Float32, Float64)
        u = Complex{T}.(wave)
        meta = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
            sampling=(dx, dx), spectral=MonochromaticChannel(λ))
        J = Backends.with_measured_ffts() do
            Optics.prepare_ghost_response(ElectricField(meta, u), (ideal, ideal),
                gaps, modes; intensity=false, fft_threads=2)
        end
        @test Backends.FFTW.get_num_threads() == 1
        expected = wave .* cis(slope * distance)
        derivative = vec(expected .* (im * slope * distance))
        seed = T.(vcat(real.(derivative), imag.(derivative)))
        tol = T === Float32 ? 3e-5 : 1e-11
        @test J.plan.reference ≈ expected rtol=tol
        @test J * ones(T, 1) ≈ seed rtol=tol
        gradient = fill(T(NaN), 1)
        mul!(gradient, J', seed)
        @test only(gradient) ≈ sum(abs2, derivative) rtol=tol
        @test iszero(@allocated mul!(gradient, J', seed))
    end
end
