# Run in a dedicated Julia process before any application creates plans.
using AdaptiveOpticsSim, LinearAlgebra, Test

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
