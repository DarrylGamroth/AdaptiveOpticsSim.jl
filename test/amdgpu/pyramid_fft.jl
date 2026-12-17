@testset "rocFFT Pyramid callbacks retain live inputs through capture" begin
    ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)
    W = WavefrontSensors
    rng = Xoshiro(0x6ba2)
    n, width, count = 96, 31, 3
    stack = AMDGPU.zeros(ComplexF32, n, n, count)
    style = Backends.execution_style(stack)
    forward, backward, ws = ext._prepare_roc_pyramid_fft(stack, width)
    batch = (; field_stack=stack, batch_size=count, fft_plan=forward, bfft_plan=backward)
    input = randn(rng, ComplexF32, n, width, count)
    mask = W._pyramid_mask_storage(ws, view(stack, :, :, 1))
    # Odd padding and an asymmetric, non-unit complex mask detect off-by-one,
    # axis and conjugation errors. The CPU transforms use explicit zeros.
    padded = zeros(ComplexF64, n, n, count)
    padded[:, (n - width) ÷ 2 .+ (1:width), :] .= input
    spectrum = Backends.fft(padded, (1, 2))
    function restore!(transmission)
        fill!(stack, ComplexF32(NaN, NaN))
        fill!(ws.tiled.field_stack, ComplexF32(NaN, NaN))
        copyto!(ws.tiled.forward_input, input)
        W._copy_pyramid_mask!(mask, transmission)
        @test Array(mask) == transmission
        return Backends.bfft(spectrum .* transmission, (1, 2))
    end
    if ext._hiprtc_handle() != C_NULL
        @test !isnothing(ws.callbacks)
    end
    GC.gc(true)
    expected = restore!(randn(rng, ComplexF32, n, n))
    W._pyramid_fft_mask_bfft!(ws, batch, mask, style,
        Backends.launch_kernel!, Backends.execute_fft_plan!)
    @test Array(stack) ≈ expected rtol=5f-6

    submit!() = W._pyramid_fft_mask_bfft!(ws, batch, mask, style,
        Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
    submit!()
    AMDGPU.synchronize()
    graph = AMDGPU.HIP.capture(submit!)
    executable = AMDGPU.HIP.instantiate(graph)
    GC.@preserve ws batch mask graph begin
        GC.gc(true)
        for _ in 1:2
            expected = restore!(randn(rng, ComplexF32, n, n))
            AMDGPU.HIP.launch(executable)
            AMDGPU.synchronize()
            @test Array(stack) ≈ expected rtol=5f-6
        end
    end

    # Reusing a callback plan with fresh execution info can silently apply
    # the mask twice. The ordinary path must still see an unmodified FFT.
    expected = restore!(randn(rng, ComplexF32, n, n))
    W._pyramid_fft_mask_bfft!(ws.tiled, batch, mask, style,
        Backends.launch_kernel!, Backends.execute_fft_plan!)
    @test Array(stack) ≈ expected rtol=5f-6

    # A resize can temporarily remove all padding. The tiled fallback must
    # remain assignable to the same workspace and bind the new packed source.
    small = similar(stack, width, width, count)
    a, b, unpadded = W._resize_pyramid_modulation_fft(ws, small)
    @test typeof(unpadded) === typeof(ws)
    @test isnothing(unpadded.callbacks)
    small_batch = (; field_stack=small, batch_size=count, fft_plan=a, bfft_plan=b)
    values = randn(rng, ComplexF32, size(small))
    copyto!(small, values)
    W._pyramid_fft_mask_bfft!(unpadded, small_batch, AMDGPU.ones(ComplexF32, width, width),
        style, Backends.launch_kernel!, Backends.execute_fft_plan!)
    @test Array(small) ≈ values .* width^2 rtol=5f-6
end
