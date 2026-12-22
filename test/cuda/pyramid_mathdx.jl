# Optional selector in a CUDA environment with MathDx 0.1.2.
module CUDAPyramidMathDxTests

using AdaptiveOpticsSim, AdaptiveOpticsSim.WavefrontSensors, Random, Test
import CUDA, FFTW, MathDx

const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
const W = WavefrontSensors
CUDA.allowscalar(false)

function check_intensity(batch, rng)
    stack = batch.field_stack
    ws = batch.fft_workspace
    n, _, count = size(stack)
    width = size(ws.columns, 2)
    T = eltype(stack)
    input = zeros(T, size(stack))
    active = ws.padding .+ (1:width)
    input[active, active, :] .= randn(rng, T, width, width, count)
    field = similar(stack, n, n)
    weights = W._pyramid_mask_storage(batch, field)
    style = Backends.execution_style(stack)
    out = similar(field, real(T))
    function propagate!()
        planes = W._pyramid_intensity_input!(ws, batch, weights, style,
            Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
        Backends.launch_kernel_async!(style, W.pyramid_modulation_batch_intensity_kernel!,
            W._pyramid_intensity_destination(ws, out), planes, inv(real(T)(n*n)), 1;
            ndrange=size(out))
    end
    fill!(stack, zero(T))
    fill!(weights, zero(T))
    propagate!()
    CUDA.synchronize()
    graph = CUDA.instantiate(CUDA.capture(propagate!))
    for _ in 1:2
        # An asymmetric, changing mask exposes swapped axes and stale capture bindings.
        mask = randn(rng, T, n, n)
        pupil = FFTW.ifft(FFTW.fft(input, (1, 2)) .* mask, (1, 2))
        expected = dropdims(sum(abs2, pupil; dims=3); dims=3)
        W._copy_pyramid_mask!(weights, mask)
        fill!(out, NaN)
        fill!(stack, T(NaN))
        fill!(ws.second_axis.spectrum, T(NaN))
        copyto!(ws.columns, input[:, active, :])
        CUDA.launch(graph)
        @test Array(out) ≈ expected rtol=(T === ComplexF32 ? 3e-5 : 2e-12)
        @test Array(parent(weights)) == permutedims(mask)
    end
end

@testset "Screen expanded single-transform blocks before compiling" begin
    dx = Provider._mathdx()
    @test !dx._expanded_block(ComplexF32, 960, v"9.0", v"0.5.0")
    @test !dx._expanded_block(ComplexF64, 1152, v"8.6", v"0.5.1")
    if CUDA.capability(CUDA.device()) == v"8.6" && pkgversion(MathDx) == v"0.1.2" &&
            MathDx.library_version() == v"0.5.0"
        for T in (ComplexF32, ComplexF64), n in (576, 768, 960, 1000, 1024, 1152, 2048)
            stack = CUDA.CuArray{T}(undef, n, n, 1)
            key = Provider._pyramid_key(stack, 1, div(n, 4))
            layouts = Provider._packed_layouts(key)
            @test Provider.FusedMaskEndpoints in layouts
            if n in (768, 960, 1152)
                @test layouts == instances(Provider.PackedForwardPyramidFFT)
                @test_throws ArgumentError Provider._read_layout(key, "dx1")
                @test_throws ArgumentError Provider._read_layout("graph-v1|model|" * key, "dx1")
            else
                @test Provider.DxSingle in layouts
            end
        end
    end
end

@testset "Optional cuFFTDx masked axis" begin
    rng = Xoshiro(443)
    backend = Backends.CUDABackend()
    @test_throws ArgumentError Provider._read_layout("pyramid-store-v4-24-4", "dx1")
    mktempdir() do dir
        for (T, policy) in ((ComplexF32, Provider.DxFour), (ComplexF64, Provider.DxSingle))
            n, width, count = 96, 23, 4
            field = CUDA.zeros(T, n, n)
            stack = similar(field, n, n, count)
            key = Provider._pyramid_key(stack, count, width)
            @test policy in Provider._packed_layouts(key)
            @test Provider._read_layout(key, Provider._layout_name(policy)) == policy
            @test !(policy in Provider._packed_layouts(Provider._pyramid_key(stack, count, n)))
            path = joinpath(dir, "choices-$T")
            choices = Provider._read_choices(path)
            choices.axes[key] = policy
            graph_key = "mathdx-$T"
            choices.axes["graph-v1|" * bytes2hex(codeunits(graph_key)) * "|" * key] = policy
            Provider._save_choices(path, choices)
            function build()
                return W._pyramid_batch_workspace(field, (; count, fft=Provider.TunedPyramidFFT()),
                    CUDA.zeros(T, width, width), CUDA.ones(real(T), count))
            end
            batch = Backends.with_fft_tuning(build, backend; cache_path=path)
            @test W._pyramid_batch_storage(batch).layout === :cufftdx
            unexpected(_) = error("cache hit ran a trial")
            hit = Backends.prepare_fft_graph(build, unexpected, unexpected, backend;
                cache_path=path, graph_key)
            @test hit.fft_workspace isa Provider.DxWorkspace
            @test hit.fft_workspace.second_axis.spectrum !== batch.fft_workspace.second_axis.spectrum
            ws = hit.fft_workspace
            if !isnothing(ws.intensity)
                data = ws.intensity.data
                @test UInt(pointer(data)) == UInt(pointer(ws.second_axis.spectrum))
                @test UInt(pointer(data)) != UInt(pointer(hit.field_stack))
                @test size(data) == size(hit.field_stack)
                storage = W._pyramid_batch_storage(hit)
                @test storage.views.intensity_bytes == sizeof(data)
                bindings = isnothing(ws.load) ? 0 : sizeof(ws.load.data)
                @test storage.owned_bytes == 2 * sizeof(hit.field_stack) +
                    sizeof(hit.pupil_phase) + sizeof(hit.operating_weights) + bindings
            end
            check_intensity(hit, rng)
            resized = W._resize_pyramid_modulation_batch(batch, similar(field, 99, 99))
            @test typeof(resized) === typeof(batch)
            @test W._pyramid_batch_storage(resized).layout === :transposed
            check_intensity(resized, rng)
        end
    end
end

end
