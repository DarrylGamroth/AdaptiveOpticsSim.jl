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

@testset "Large Pyramid batches store intensity only for the intensity consumer" begin
    ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)
    W = WavefrontSensors
    rng = Xoshiro(0x175)
    n, width, count = 256, 97, 16
    stack = AMDGPU.zeros(ComplexF32, n, n, count)
    style = Backends.execution_style(stack)
    # Resize across the store threshold without changing the workspace type.
    small = similar(stack, 128, 128, count)
    _, _, original = ext._prepare_roc_pyramid_fft(small, width)
    forward, backward, ws = W._resize_pyramid_modulation_fft(original, stack)
    @test typeof(ws) === typeof(original)
    if ext._hiprtc_handle() != C_NULL
        @test isnothing(original.callbacks.intensity)
        qualified = ext._radeon_680m(ext._device_facts(stack))
        @test !isnothing(ws.callbacks.intensity) == qualified
        if qualified
            @test pointer(ws.callbacks.intensity.planes) == pointer(ws.tiled.field_stack)
        end
    end
    batch = (; field_stack=stack, batch_size=count, fft_plan=forward, bfft_plan=backward)
    mask = W._pyramid_mask_storage(ws, view(stack, :, :, 1))
    out = AMDGPU.zeros(Float32, n, n)
    input = randn(rng, ComplexF32, n, width, count)
    padded = zeros(ComplexF64, size(stack))
    padded[:, (n - width) ÷ 2 .+ (1:width), :] .= input
    spectrum = Backends.fft(padded, (1, 2))
    function restore_batch!(gain, transmission)
        fill!(stack, ComplexF32(NaN, NaN))
        fill!(ws.tiled.field_stack, ComplexF32(NaN, NaN))
        copyto!(ws.tiled.forward_input, input .* gain)
        W._copy_pyramid_mask!(mask, transmission)
    end
    function submit_batch!(first_point)
        planes = WavefrontSensors._pyramid_intensity_input!(ws, batch, mask, style,
            Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
        scale = WavefrontSensors.pyramid_bfft_amplitude_scale(Float32, n)
        Backends.launch_kernel_async!(style,
            WavefrontSensors.pyramid_modulation_batch_intensity_kernel!,
            out, planes, scale, first_point; ndrange=size(out))
    end

    transmission = randn(rng, ComplexF32, n, n)
    restore_batch!(1f0, transmission)
    submit_batch!(1)
    AMDGPU.synchronize()
    if !isnothing(ws.callbacks) && !isnothing(ws.callbacks.intensity)
        restore_batch!(1f0, transmission)
        # The raw rocFFT call allocates a fresh pointer array on the host.
        before = AMDGPU.alloc_stats.alloc_count
        bytes = @allocated submit_batch!(1)
        AMDGPU.synchronize()
        @test AMDGPU.alloc_stats.alloc_count == before
        @test bytes == 0
    end
    graph = AMDGPU.HIP.capture(() -> submit_batch!(1))
    executable = AMDGPU.HIP.instantiate(graph)
    GC.@preserve ws batch mask out graph begin
        GC.gc(true)
        for gain in (1f16, 1f0)
            # At high gain squaring the unnormalized inverse would overflow.
            transmission .= randn(rng, ComplexF32, n, n)
            field = Backends.ifft(spectrum .* transmission, (1, 2)) .* gain
            expected = abs2.(field)
            image = dropdims(sum(expected; dims=3); dims=3)
            fill!(out, NaN32)
            restore_batch!(gain, transmission)
            AMDGPU.HIP.launch(executable)
            AMDGPU.synchronize()
            if !isnothing(ws.callbacks) && !isnothing(ws.callbacks.intensity)
                @test Array(ws.callbacks.intensity.planes) ≈ expected rtol=5e-6
            end
            actual = Array(out)
            @test all(isfinite, actual)
            @test Float64.(actual) ≈ image rtol=5e-6
            @test sum(Float64, actual) ≈ sum(image) rtol=5e-6
        end
    end

    # A later batch adds its own intensity to the first one. The explicit
    # complex inverse still returns the full field on the very same plans.
    restore_batch!(0.5f0, transmission)
    submit_batch!(count + 1)
    AMDGPU.synchronize()
    expected = Backends.ifft(spectrum .* transmission, (1, 2))
    @test Array(out) ≈ 1.25 .* dropdims(sum(abs2, expected; dims=3); dims=3) rtol=5e-6
    restore_batch!(1f0, transmission)
    W._pyramid_fft_mask_bfft!(ws, batch, mask, style,
        Backends.launch_kernel!, Backends.execute_fft_plan!)
    @test Array(stack) ≈ n^2 .* expected rtol=5e-6
end

@testset "Pyramid batch selection and resize on AMDGPU" begin
    W = WavefrontSensors
    ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)
    field = AMDGPU.zeros(ComplexF32, 512, 512)
    style = Backends.execution_style(field)
    split = W._pyramid_batch_selection(style, field, 96, 256)
    qualified = ext._radeon_680m(ext._device_facts(field))
    @test split.count == (qualified ? 16 : 32)
    @test !qualified || split.fft isa ext.PackedPyramidFFT
    @test W._pyramid_batch_selection(style, field, 96, 257).count == 32
    @test W._pyramid_batch_selection(style, field, 97, 256).count == 1
    # Exercise packed ownership on all devices independently of preference.
    packed = (; count=16, fft=ext.PackedPyramidFFT())
    batch = W._pyramid_batch_workspace(field, packed, similar(field, 256, 256),
        AMDGPU.ones(Float32, 96))
    ws = batch.fft_workspace
    bytes = W._pyramid_batch_storage(batch)
    @test bytes.layout === :transposed
    @test bytes.views.packed_bytes == 512 * 256 * 16 * 8
    @test bytes.stack_bytes == bytes.spectrum_bytes == sizeof(field) * packed.count
    @test bytes.owned_bytes == 2 * 512^2 * 16 * 8 + 256^2 * 8 + 96 * 4
    @test bytes.total_bytes == bytes.owned_bytes + bytes.work_bytes
    @test pointer(ws.tiled.forward_input) == pointer(batch.field_stack)
    if !isnothing(ws.callbacks) && qualified
        @test bytes.callbacks === :intensity
        @test bytes.views.intensity_bytes == 512^2 * 16 * 4
        @test pointer(ws.callbacks.intensity.planes) == pointer(ws.tiled.field_stack)
    end

    # Removing padding disables callbacks. Restoring it must bind the new stack.
    small = W._resize_pyramid_modulation_batch(batch, similar(field, 256, 256))
    @test W._pyramid_batch_storage(small).layout === :transposed
    @test W._pyramid_batch_storage(small).callbacks === :none
    restored = W._resize_pyramid_modulation_batch(small, field)
    @test W._pyramid_batch_storage(restored) == bytes
    @test restored.pupil_phase === batch.pupil_phase
    @test restored.operating_weights === batch.operating_weights
    @test pointer(restored.fft_workspace.tiled.forward_input) == pointer(restored.field_stack)

    tel = Telescope(; resolution=16, diameter=8, T=Float32, backend=AMDGPUBackend())
    pupil = PupilFunction(tel)
    sensor = PyramidWFS(tel; pupil_samples=4, modulation_points=32, T=Float32)
    propagation = W.pyramid_propagation_workspace(sensor)
    original = propagation.modulation_batch
    binding = W._pyramid_modulation_batch_workspace_binding(original)
    old_field, revision = propagation.field, propagation.revision
    source = Source(; band=:I, magnitude=0, T=Float32)
    image = similar(propagation.intensity)
    W.pyramid_intensity!(image, sensor, pupil, source)
    reference = Array(image)
    @test sum(reference) > 0
    @test original.batch_size == 32
    # 32 planes just exceed the 256 MiB main-stack budget on the larger grid.
    @test_throws InvalidConfiguration W.ensure_pyramid_buffers!(sensor, 1025, pupil)
    @test propagation.field === old_field
    @test propagation.revision == revision
    @test W._pyramid_modulation_batch_workspace_binding(propagation.modulation_batch) === binding
    W.ensure_pyramid_buffers!(sensor, 48, pupil)
    updated = propagation.modulation_batch
    @test propagation.revision == revision + 1
    @test updated.pupil_phase === original.pupil_phase
    @test size(updated.field_stack) == (48, 48, 32)
    storage = W._pyramid_batch_storage(updated)
    @test storage.layout === :native
    @test storage.work_bytes == sizeof(updated.fft_plan.workarea) +
        sizeof(updated.bfft_plan.workarea)
    @test storage.total_bytes == storage.owned_bytes + storage.work_bytes

    # Return to the original sampling through the ordinary optical entry point.
    fill!(image, Float32(NaN))
    W.pyramid_intensity!(image, sensor, pupil, source)
    @test propagation.revision == revision + 2
    @test Array(image) ≈ reference rtol=5f-6

    # A native 2-D plan can retain nonzero work areas even when both
    # transposed axes need none. Check the provider's actual allocations.
    stack = AMDGPU.zeros(ComplexF32, 480, 480, 2)
    forward, backward, native = W._prepare_pyramid_native_fft(stack)
    direct = W.PyramidModulationBatchWorkspace(stack, similar(field, 16, 16),
        AMDGPU.ones(Float32, 2), forward, backward, 2, native)
    work = sizeof(forward.workarea) + sizeof(backward.workarea)
    @test W._pyramid_batch_storage(direct).total_bytes ==
        sizeof(stack) + 16^2 * 8 + 2 * 4 + work
end


@testset "Radeon Pyramid preference boundaries" begin
    ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)
    apu = (; arch="gfx1030", integrated=true, processors=6, l2_bytes=2 * 1024^2)
    threshold = 8 * 1024^2
    @test !ext._prefer_intensity_store(apu, threshold - 1)
    @test ext._prefer_intensity_store(apu, threshold)
    for change in ((; arch="gfx1100"), (; integrated=false), (; processors=12), (; l2_bytes=0))
        @test !ext._prefer_intensity_store(merge(apu, change), threshold)
    end
end
