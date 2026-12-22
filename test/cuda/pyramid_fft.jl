module CUDAPyramidFFTTests

using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim, AdaptiveOpticsSim.WavefrontSensors, Random, Test
import CUDA, FFTW
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
CUDA.allowscalar(false)

@testset "CUDA Pyramid FFT layout selection" begin
    mktempdir() do dir
        backend = Backends.CUDABackend()
        path = joinpath(dir, "choices")
        cached(f) = Backends.with_fft_tuning(f, backend; cache_path=path)
        for T in (Float32, Float64)
            telescope = Telescope(resolution=16, diameter=T(8), T=T, backend=backend)
            function prepare()
                sensor = PyramidWFS(telescope; pupil_samples=4, diffraction_padding=4,
                    modulation=T(0.7), modulation_points=4, T=T)
                return WavefrontSensors.pyramid_propagation_workspace(sensor).modulation_batch
            end
            default = prepare()
            @test default.fft_workspace isa WavefrontSensors.NoPyramidModulationFFTWorkspace
            first_batch = cached(prepare)
            @test first_batch.batch_size == default.batch_size
            key = Provider._pyramid_key(first_batch.field_stack, 4, 16)
            choices = Provider._read_choices(path)
            @test haskey(choices.axes, key)
            rng = Xoshiro(412)
            input = randn(rng, Complex{T}, size(first_batch.field_stack))
            mask = randn(rng, Complex{T}, 64, 64)
            reference = FFTW.bfft(FFTW.fft(input, (1, 2)) .* mask, (1, 2))
            for axes in (true, false)
                choices.axes[key] = axes
                Provider._save_choices(path, choices)
                batch = cached() do
                    result = prepare()
                    @test !Provider._tune_ffts[].changed[]
                    return result
                end
                @test batch.field_stack !== first_batch.field_stack
                workspace = batch.fft_workspace
                @test (workspace isa WavefrontSensors.PyramidTransposeFFTWorkspace) == axes
                copyto!(batch.field_stack, input)
                weights = CUDA.CuArray(mask)
                WavefrontSensors._pyramid_fft_mask_bfft!(workspace, batch, weights,
                    Backends.execution_style(weights), Backends.launch_kernel_async!,
                    Backends.enqueue_fft_plan!)
                @test Array(batch.field_stack) ≈ reference rtol=(T === Float32 ? 3e-5 : 2e-12)
                @test Array(weights) == mask
                resized = WavefrontSensors._resize_pyramid_modulation_batch(batch,
                    CUDA.zeros(Complex{T}, 67, 67))
                @test typeof(resized) === typeof(batch)
                @test resized.batch_size == batch.batch_size
            end
            @test typeof(prepare()) === typeof(default)
        end
    end
end

@testset "Packed Pyramid choices survive operator and graph cache hits" begin
    W = WavefrontSensors
    backend = Backends.CUDABackend()
    mktempdir() do dir
        path = joinpath(dir, "choices")
        for T in (ComplexF32, ComplexF64)
            stack = CUDA.zeros(T, 35, 35, 3)
            key = Provider._pyramid_key(stack, 6, 12)
            @test key != Provider._pyramid_key(stack, 6, 13)
            @test key != Provider._pyramid_key(stack, 3, 12)
            full = Provider._pyramid_key(stack, 6, 35)
            @test !Provider._supports_packing(full)
            @test_throws ArgumentError Provider._read_layout(full, "packed")
            @test_throws ArgumentError Provider._read_layout(Provider._fft_key(stack), "packed")
            choices = Provider._read_choices(path)
            choices.axes[key] = Provider.PackedColumns
            Provider._save_choices(path, choices)
            packed = Backends.with_fft_tuning(backend; cache_path=path) do
                pair = W._prepare_pyramid_modulation_fft(Provider.TunedPyramidFFT(),
                    stack, 6, 12)
                @test !Provider._tune_ffts[].changed[]
                return last(pair)
            end
            @test size(packed.columns) == (35, 12, 3)
            @test !(last(Provider._tune_pyramid(stack, 35)) isa Provider.PackedForwardPyramidFFT)

            # Force the graph winner so the hit test is independent of timing.
            graph_key = "packed-$T"
            prefix = "graph-v1|" * bytes2hex(codeunits(graph_key)) * "|"
            choices.axes[prefix * key] = Provider.PackedColumns
            Provider._save_choices(path, choices)
            saved = read(path)
            unexpected(_) = error("cache hit replayed a trial")
            owner = Backends.prepare_fft_graph(unexpected, unexpected, backend;
                    graph_key, cache_path=path) do
                W._prepare_pyramid_modulation_fft(Provider.TunedPyramidFFT(),
                    similar(stack), 6, 12)
            end
            @test last(owner) isa Provider.PackedForwardWorkspace
            @test last(owner).columns !== packed.columns
            @test read(path) == saved
        end
    end
end

@testset "Packed graph search retains earlier winners" begin
    padded = ["pyramid-padded-v2-12-3|device", "pyramid-padded-v2-18-3|device"]
    baseline = Dict(key => false for key in [padded; "fft|device"])
    attempts = Ref(0)
    winner = Provider._search_fft_layouts((; layouts=baseline), 10) do best, proposal
        @test proposal["fft|device"] isa Bool
        attempts[] += 1
        return (; layouts=proposal)
    end
    @test attempts[] == 7 + length(padded)
    @test all(key -> winner[key] isa Provider.PackedForwardPyramidFFT, padded)
end

@testset "Padded 2048 rate policy and explicit tuning" begin
    W = WavefrontSensors
    field = CUDA.zeros(ComplexF32, 2048, 2048)
    style = Backends.execution_style(field)
    choice(width, points) = W._pyramid_batch_selection(style, field, points, width)
    expected = Provider._sm86_5mib(Provider._device_facts(field)) &&
        Provider._can_fuse_pyramid(field) && CUDA.math_mode() == CUDA.DEFAULT_MATH
    selected = choice(512, 24)
    if expected
        @test selected.count == 4
        @test selected.fft in (Provider.FusedMaskEndpoints, Provider.DxSingle)
        isnothing(Provider._mathdx()) && @test selected.fft == Provider.FusedMaskEndpoints
    else
        @test selected.count == 8
        @test selected.fft === style
    end
    @test choice(511, 24).fft === style
    @test choice(512, 25).fft === style
    tuned = Backends.with_fft_tuning(Backends.CUDABackend()) do
        choice(512, 24)
    end
    @test tuned.count == 8
    @test tuned.fft isa Provider.TunedPyramidFFT
end

@testset "Packed forward transform restores physical axes at detection" begin
    W = WavefrontSensors
    style = Backends.execution_style(CUDA.zeros(ComplexF32, 1, 1))
    facts = (; capability=v"8.6", l2_bytes=5 * 1024^2)
    select(device, n, width, points) =
        Provider._pyramid_preference(style, device, n, points, width).fft
    policy = select(facts, 960, 240, 24)
    @test policy isa Provider.PackedForwardPyramidFFT
    @test select(facts, 960, 239, 24) === style
    @test select(facts, 960, 240, 23) === style
    @test select(facts, 961, 240, 24) === style
    @test select(merge(facts, (; capability=v"8.9")), 960, 240, 24) === style
    @test select(merge(facts, (; l2_bytes=4 * 1024^2)), 960, 240, 24) === style
    @test Backends.with_fft_tuning(Backends.CUDABackend()) do
        field = CUDA.zeros(ComplexF32, 32, 32)
        W._pyramid_fft_layout(policy, field, 3, 3 * sizeof(field)) isa Provider.TunedPyramidFFT
    end

    rng = Xoshiro(427)
    for (n, width) in ((32, 8), (35, 12))
        count = 3
        field = CUDA.zeros(ComplexF32, n, n)
        batch = W._pyramid_batch_workspace(field, (; count, fft=policy),
            CUDA.zeros(ComplexF32, width, width), CUDA.ones(Float32, count))
        ws = batch.fft_workspace
        @test W._pyramid_batch_storage(batch).spectrum_bytes == n * width * count * 8
        @test last(W._pyramid_modulation_batch_workspace_binding(batch)) === ws
        resized = W._resize_pyramid_modulation_batch(batch, CUDA.zeros(ComplexF32, n+2, n+2))
        @test typeof(resized) === typeof(batch)
        @test size(resized.fft_workspace.columns) == (n+2, width, count)
        @test resized.fft_workspace.columns !== ws.columns

        # An asymmetric complex mask detects a swapped or conjugated focal axis.
        input = zeros(ComplexF32, n, n, count)
        active = div(n - width, 2) .+ (1:width)
        input[active, active, :] .= randn(rng, ComplexF32, width, width, count)
        mask = randn(rng, ComplexF32, n, n)
        pupil = FFTW.ifft(FFTW.fft(input, (1, 2)) .* mask, (1, 2))
        expected = dropdims(sum(abs2, pupil; dims=3); dims=3)
        weights = W._pyramid_mask_storage(ws, field)
        W._copy_pyramid_mask!(weights, mask)
        copyto!(W._pyramid_fft_input(ws, batch.field_stack), input[:, active, :])
        fill!(batch.field_stack, ComplexF32(NaN))
        planes = W._pyramid_intensity_input!(ws, batch, weights, style,
            Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
        out = CUDA.fill(NaN32, n, n)
        destination = W._pyramid_intensity_destination(ws, out)
        for first_point in (1, 4)
            Backends.launch_kernel_async!(style, W.pyramid_modulation_batch_intensity_kernel!,
                destination, planes, inv(Float32(n*n)), first_point; ndrange=size(out))
            @test Array(out) ≈ (first_point == 1 ? expected : 2 * expected) rtol=3e-5
        end
        @test Array(parent(weights)) == permutedims(mask)
    end
end

@testset "CUDA Pyramid fused mask store" begin
    W = WavefrontSensors
    n, width, count = 512, 128, 2
    stack = CUDA.zeros(ComplexF32, n, n, count)
    @test !Provider._can_fuse_pyramid(similar(stack, Complex{Float16}))
    @test !Provider._can_fuse_pyramid(similar(stack, 256, 255, count))
    @test !Provider._can_fuse_pyramid(similar(stack, 514, 514, count))
    policy = Provider.FusedMask
    @test_throws ArgumentError Provider._read_layout("pyramid-padded-v2-128-2", "fused")
    if Provider._can_fuse_pyramid(stack)
        key = Provider._pyramid_key(stack, count, width)
        @test Provider._read_layout(key, "fused") === policy
        visited = Provider._FFTLayout[]
        winner = Provider._search_fft_layouts((; layouts=Dict(key => false)), 0) do best, proposal
            push!(visited, proposal[key])
            return (; layouts=proposal)
        end
        @test visited == [true, instances(Provider.PackedForwardPyramidFFT)...]
        @test winner[key] === Provider.FusedMaskEndpoints
        for layout in instances(Provider.PackedForwardPyramidFFT)
            name = Provider._layout_name(layout)
            @test Provider._read_layout(key, name) === layout
            @test Provider._read_layout("graph-test|model|" * key, name) === layout
        end
        @test_throws ArgumentError Provider._read_layout("pyramid-store-v3-128-2", "fused-load")
        field = similar(stack, n, n)
        batch = W._pyramid_batch_workspace(field, (; count, fft=policy),
            CUDA.zeros(ComplexF32, width, width), CUDA.ones(Float32, count))
        ws = batch.fft_workspace
        @test W._pyramid_batch_storage(batch).callbacks === :mask
        mask = W._pyramid_mask_storage(batch, field)
        @test parent(mask) === ws.store.data
        resized = W._resize_pyramid_modulation_batch(batch, similar(field, 514, 514))
        @test typeof(resized) == typeof(batch)
        @test isnothing(resized.fft_workspace.store)
        @test size(W._pyramid_mask_storage(resized, similar(field, 514, 514))) == (514, 514)

        rng = Xoshiro(432)
        active = div(n - width, 2) .+ (1:width)
        input = zeros(ComplexF32, n, n, count)
        input[active, active, :] .= randn(rng, ComplexF32, width, width, count)
        spectrum = FFTW.fft(input, (1, 2))
        style = Backends.execution_style(stack)
        function propagate!(weights)
            W._pyramid_intensity_input!(ws, batch, weights, style,
                Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
        end
        # A different address must use the plain plan. Returning to the bound
        # address must read the new coefficients, even after graph capture.
        alternate = transpose(similar(field))
        stream = CUDA.CuStream(; flags=CUDA.STREAM_NON_BLOCKING)
        for weights in (mask, alternate, mask)
            host = randn(rng, ComplexF32, n, n)
            W._copy_pyramid_mask!(weights, host)
            reference = FFTW.bfft(spectrum .* host, (1, 2))
            copyto!(ws.columns, input[:, active, :])
            propagate!(weights)
            CUDA.synchronize()
            graph = CUDA.stream!(stream) do
                CUDA.capture(() -> propagate!(weights); stream)
            end
            executable = CUDA.instantiate(graph)
            GC.gc(false)
            for factor in (1f0, -0.5f0)
                W._copy_pyramid_mask!(weights, factor .* host)
                copyto!(ws.columns, input[:, active, :])
                fill!(batch.field_stack, ComplexF32(NaN))
                CUDA.synchronize()
                CUDA.launch(executable, stream)
                CUDA.synchronize(stream)
                actual = permutedims(Array(batch.field_stack), (2, 1, 3))
                @test actual ≈ factor .* reference rtol=3e-5
            end
        end
    end
end

@testset "CUDA Pyramid endpoint callbacks preserve the active tilt" begin
    W = WavefrontSensors
    probe = CUDA.zeros(ComplexF32, 512, 512, 1)
    for (T, n, width, count) in ((Float32, 512, 127, 3), (Float64, 256, 63, 2),
            (Float32, 1152, 288, 2), (Float64, 1152, 288, 2))
        Provider._can_fuse_pyramid(probe) || continue
        rng = Xoshiro(434)
        stack = similar(probe, Complex{T}, n, n, count)
        @test Provider._can_fuse_pyramid(stack)
        forward, backward, ws = Provider._packed_forward_plans(stack, width,
            Provider.FusedMaskEndpoints)
        @test !isnothing(ws.load) && !isnothing(ws.intensity)
        # Only the last point in a second batch contributes. An incorrect
        # pointer, stride or point origin changes the expected spot pattern.
        @test ws.intensity.workarea === backward.workarea
        weights = zeros(T, 2count)
        weights[end] = T(0.7)
        batch = (; field_stack=stack, fft_plan=forward, bfft_plan=backward,
            batch_size=count, operating_weights=CUDA.CuArray(weights))
        phases = ntuple(_ -> randn(rng, Complex{T}, width, 2count), 2)
        field = randn(rng, Complex{T}, width, width)
        mask = randn(rng, Complex{T}, n, n)
        copyto!(ws.store.data, permutedims(mask))
        offset = div(n - width, 2)
        active = offset .+ (1:width)
        center = Optics._fraunhofer_centering_phases(field, n)
        # Non-binary scale detects truncation of the high half of a Float64.
        scale = T(0.71000000013)
        amplitude = rand(rng, T, width, width)
        pupil = (; amplitude=CUDA.CuArray(amplitude), phase=CUDA.CuArray(field), scale)
        incident = T === Float64 ? pupil : CUDA.CuArray(field)
        args = (; input=incident, phases=map(CUDA.CuArray, phases),
            phasor=Optics._CenteringPhasor(CUDA.CuArray(center)), offset,
            resolution=width, first_point=count + 1)
        input = zeros(Complex{T}, n, n)
        if T === Float64
            field .*= scale .* amplitude
        end
        tilt = phases[1][:, end] * transpose(phases[2][:, end])
        input[active, active] .= weights[end] .* field .* tilt .*
            Optics._CenteringPhasor(center)[active, active]
        expected = abs2.(FFTW.ifft(FFTW.fft(input) .* mask))
        fill!(ws.intensity.data, T(NaN))
        fill!(ws.columns, Complex{T}(NaN))
        planes = W._pyramid_modulated_planes!(ws, batch, args, transpose(ws.store.data),
            Backends.execution_style(stack), Backends.launch_kernel_async!,
            Backends.enqueue_fft_plan!)
        @test planes === ws.intensity.data
        @test Array(planes[:, :, end]) ≈ transpose(expected) rtol=(T === Float32 ? 3e-5 : 2e-12)
        @test all(iszero, view(planes, :, :, 1:(count - 1)))
    end
end

end
