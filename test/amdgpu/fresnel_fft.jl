@testset "Fresnel FFT layout and normalization" begin
    rng = Xoshiro(7861)
    for T in (Float32, Float64), n in (7, 35, 480)
        input = randn(rng, Complex{T}, n, n)
        # A physical free-space transfer on a square grid is symmetric.
        # An asymmetric unit-modulus mask exposes both axis swaps and conjugation.
        mask = cispi.(rand(rng, T, n, n))
        expected = Backends.ifft(Backends.fft(ComplexF64.(input)) .* ComplexF64.(mask))
        values, transfer = AMDGPU.ROCArray(input), AMDGPU.ROCArray(mask)
        native = Optics._NativeFresnelFFT(Backends.plan_fft_backend!(values),
            Backends.plan_ifft_backend!(values))
        transposed = Backends._plan_transposed_fft(values, Optics._fresnel_backward_axis!)
        @test !Base.mightalias(transposed.spectrum, values)
        for layout in (native, transposed)
            # Scale back before measuring power so its square stays representable.
            exponent = T === Float32 ? 80 : 600
            for scale in (exp2(T(-exponent)), one(T), exp2(T(exponent)))
                copyto!(values, input .* scale)
                Optics._enqueue_fresnel!(values, transfer, layout)
                result = ComplexF64.(Array(values)) ./ Float64(scale)
                @test result ≈ expected rtol=50eps(T)
                @test sum(abs2, result) ≈ sum(abs2, ComplexF64.(input)) rtol=50eps(T)
            end
        end
    end
end
