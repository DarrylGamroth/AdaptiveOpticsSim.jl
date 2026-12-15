@testset "Fresnel FFT layout and normalization" begin
    rng = Xoshiro(7861)
    streams = (AMDGPU.stream(), AMDGPU.HIPStream())
    for T in (Float32, Float64), n in (7, 35, 480)
        input = randn(rng, Complex{T}, n, n)
        # A physical free-space transfer on a square grid is symmetric.
        # An asymmetric unit-modulus mask exposes both axis swaps and conjugation.
        mask = cispi.(rand(rng, T, n, n))
        expected = Backends.ifft(Backends.fft(ComplexF64.(input)) .* ComplexF64.(mask))
        values, transfer = AMDGPU.ROCArray(input), AMDGPU.ROCArray(mask)
        native = Optics._NativeFresnelFFT(
            Backends._prepare_inplace_fft(Backends.plan_fft_backend!(values)),
            Backends._prepare_inplace_fft(Backends.plan_ifft_backend!(values)))
        transposed = Backends._prepare_inplace_fft(
            Backends._plan_transposed_fft(values, Optics._fresnel_backward_axis!))
        @test !Base.mightalias(transposed.spectrum, values)
        for layout in (native, transposed)
            # Scale back before measuring power so its square stays representable.
            exponent = T === Float32 ? 80 : 600
            for (scale, stream) in zip((exp2(T(-exponent)), one(T), exp2(T(exponent))),
                    (first(streams), last(streams), first(streams)))
                copyto!(values, input .* scale)
                AMDGPU.stream!(stream) do
                    Optics._enqueue_fresnel!(values, transfer, layout)
                end
                result = ComplexF64.(Array(values)) ./ Float64(scale)
                @test result ≈ expected rtol=50eps(T)
                @test sum(abs2, result) ≈ sum(abs2, ComplexF64.(input)) rtol=50eps(T)
            end
        end
    end
end

@testset "Separable layered transfers preserve dense rounding and cutoff" begin
    for n in (31, 32), band_limit_factor in (1.0, 0.625)
        values = AMDGPU.ones(ComplexF32, n, n)
        field = train_graph_field(values; wavelength=769.123e-9, pitch=0.015)
        _, dense = Optics._prepare_fresnel_transfer(field.metadata, 4500.123; band_limit_factor)
        _, compact = Optics._prepare_fresnel_transfer(field.metadata, 4500.123;
            band_limit_factor, prototype=values)
        @test compact.axis isa AMDGPU.ROCVector{ComplexF64}
        @test length(compact.axis) == n
        Optics._complex_hadamard!(Backends.execution_style(values), values, transpose(compact))
        @test Array(values) == Array(dense)
    end
end

@testset "Only the final Fresnel axis scales captured output" begin
    # The same batch shape is also used by unnormalized backward transforms.
    # A scaled handle returned to AMDGPU's cache would silently scale those too.
    for T in (Float32, Float64)
        n = 35
        input = zeros(Complex{T}, n, n)
        input[1, :] .= complex.(T.(1:n), T(-2))
        values = AMDGPU.ROCArray(input)
        expected = repeat(input[1:1, :], n, 1)
        plan = Optics._fresnel_backward_axis!(values, (1,))
        Backends.enqueue_fft_plan!(values, plan)
        AMDGPU.synchronize()
        graph = AMDGPU.HIP.capture() do
            Backends.enqueue_fft_plan!(values, plan)
        end
        executable = AMDGPU.HIP.instantiate(graph)
        GC.@preserve plan graph values begin
            GC.gc(true)
            for gain in (one(T), T(-3))
                copyto!(values, input .* gain)
                AMDGPU.HIP.launch(executable)
                AMDGPU.synchronize()
                @test Array(values) ≈ expected .* (gain / T(n^2)) rtol=8eps(T)
            end
        end
        finalize(plan)
        copyto!(values, input)
        inverse = Backends.plan_bfft_backend!(values, (1,))
        Backends.enqueue_fft_plan!(values, inverse)
        @test Array(values) ≈ expected rtol=8eps(T)
    end
end
