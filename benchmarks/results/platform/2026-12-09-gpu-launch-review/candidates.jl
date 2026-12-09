# Standalone review harness for captured sample-to-mosaic and spectral packing.
using Random, Statistics, LinearAlgebra, KernelAbstractions, Test

const backend_name = first(ARGS)
if backend_name == "cuda"
    import CUDA
    @assert CUDA.functional()
    CUDA.allowscalar(false)
    const DeviceArray = CUDA.CuArray
elseif backend_name in ("amd", "amdgpu")
    import AMDGPU
    @assert AMDGPU.functional()
    AMDGPU.allowscalar(false)
    const DeviceArray = AMDGPU.ROCArray
else
    error("Select cuda or amdgpu")
end

using AdaptiveOpticsSim
const B = AdaptiveOpticsSim.Backends
const O = AdaptiveOpticsSim.Optics
const W = AdaptiveOpticsSim.WavefrontSensors
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)

function native_nodes(captured)
    count = Ref{Csize_t}(0)
    if backend_name == "cuda"
        CUDA.CUDACore.cuGraphGetNodes(captured.graph, C_NULL, count)
    else
        AMDGPU.HIP.hipGraphGetNodes(captured.graph, C_NULL, count)
    end
    return Int(count[])
end

function replay!(graph, context)
    B._launch_prepared_device_graph!(graph, context)
    B._synchronize_prepared_device_execution_context!(context)
    return nothing
end

function paired_timings(run!, graphs, samples, repeats)
    times = (Float64[], Float64[])
    for sample in 1:samples
        for i in (isodd(sample) ? (1, 2) : (2, 1))
            start = time_ns()
            for _ in 1:repeats
                run!(graphs[i])
            end
            push!(times[i], (time_ns() - start) / (1000 * repeats))
        end
    end
    return (; median_us=map(median, times),
        paired_ratio=quantile(times[2] ./ times[1], [0.25, 0.5, 0.75]))
end

function measure(label, context, original, candidate, observed, poison!, change!; repeats=4)
    original()
    candidate()
    B._synchronize_prepared_device_execution_context!(context)
    graphs = map((original, candidate)) do operation
        B._capture_prepared_device_graph(context) do
            operation()
            nothing
        end
    end
    for iteration in 1:2
        iteration == 2 && change!()
        replay!(graphs[1], context)
        reference = map(Array, observed)
        @test all(values -> all(isfinite, values), reference)
        poison!()
        replay!(graphs[2], context)
        @test all(map(isequal, reference, map(Array, observed)))
    end
    for _ in 1:8, graph in graphs
        replay!(graph, context)
    end
    GC.gc(false)
    times = paired_timings(graph -> replay!(graph, context), graphs, 31, repeats)
    println((; gpu=backend_name, label, nodes=map(native_nodes, graphs), times..., parity=:exact))
    flush(stdout)
end

@kernel function sample_to_mosaic!(mosaic, cube, intensity, mask, ratio, n_sub, pad, n_out)
    i, j, u, v = @index(Global, NTuple)
    lenslet = W.sh_lenslet_index(i, j, n_sub)
    value = zero(eltype(cube))
    if @inbounds mask[i, j]
        value = W._sh_sample_detector_cell(intensity, lenslet, u, v, pad, n_out, ratio)
    end
    @inbounds cube[lenslet, u, v] = value
    @inbounds mosaic[(i-1)*n_out+u, (j-1)*n_out+v] = value
end

function sample_benchmark()
    n_sub, n_out, pad = 16, 22, 44
    rng = MersenneTwister(652)
    intensity = DeviceArray(rand(rng, Float32, pad, pad, n_sub^2))
    mask = DeviceArray(rand(rng, Bool, n_sub, n_sub))
    cube = similar(intensity, n_sub^2, n_out, n_out)
    mosaic = similar(intensity, n_sub * n_out, n_sub * n_out)
    ratio = 1.25f0
    dims = (n_sub, n_sub, n_out, n_out)
    context = B._prepare_device_execution_context(mosaic)
    style = B.execution_style(mosaic)
    function original()
        B.launch_kernel_async!(style, W.sh_sample_spot_stack_kernel!, cube, intensity,
            mask, ratio, n_sub, pad, n_out; ndrange=dims)
        B.launch_kernel_async!(style, W._shack_hartmann_rate_map_copy_kernel!,
            mosaic, cube, n_sub, n_out, n_out, 0; ndrange=dims)
    end
    candidate() = B.launch_kernel_async!(style, sample_to_mosaic!, mosaic, cube,
        intensity, mask, ratio, n_sub, pad, n_out; ndrange=dims)
    function poison!()
        fill!(cube, NaN32)
        fill!(mosaic, NaN32)
    end
    B._with_prepared_device_execution_context(context) do
        measure("SH sample + mosaic (16x16x22x22)", context, original, candidate,
            (cube, mosaic), poison!, () -> (intensity .*= 0.7f0))
    end
end

@kernel function pack_envelopes!(packed, envelopes, rows)
    row, col, plane = @index(Global, NTuple)
    @inbounds packed[row+(col-1)*rows, plane] = envelopes[plane][row, col]
end

function spectral_benchmark(::Type{T}, mode, shape; strided=false, table=false) where {T}
    rng = MersenneTwister(342)
    n_path, n_anchor, n_channel = 13, 3, 8
    host = [randn(rng, Complex{T}, shape) for _ in 1:(n_path * n_anchor)]
    inputs = map(host) do envelope
        strided || return DeviceArray(envelope)
        parent = DeviceArray(zeros(Complex{T}, 2shape[1], 2shape[2]))
        bound = view(parent, 2:2:2shape[1], 2:2:2shape[2])
        bound .= DeviceArray(envelope)
        return bound
    end
    basis = randn(rng, T, n_channel, n_anchor)
    coefficients = randn(rng, Complex{T}, n_channel, n_path)
    visibility = [Matrix{Complex{T}}(I, n_path, n_path) for _ in 1:n_channel]
    channels = O.SpectralBundle(range(T(600e-9), T(820e-9); length=n_channel),
        ones(T, n_channel); T)
    owner = O.prepare_spectral_synthesis(inputs, basis, coefficients, visibility,
        channels; summation=mode)
    calibration = owner.plan.resident_calibration
    output = owner.products.output
    style = B.execution_style(output)
    fields = owner.workspace.packed_channel_fields
    packed = owner.workspace.packed_envelopes
    context = B._prepare_device_execution_context(output)

    # owner.envelopes keeps the allocations behind both sets of bindings live.
    convert_binding = backend_name == "cuda" ? CUDA.cudaconvert : AMDGPU.rocconvert
    bindings = table ? DeviceArray(map(convert_binding, inputs)) : Tuple(inputs)
    function candidate()
        B.launch_kernel_async!(style, pack_envelopes!, packed, bindings, shape[1];
            ndrange=(shape..., length(bindings)))
        B.launch_kernel_async!(style, O._spectral_synthesis_fields_kernel!, fields, packed,
            calibration.basis, calibration.coefficients, calibration.weights, n_anchor,
            mode === :coherent_modes; ndrange=size(fields))
        coherence = mode === :coherent_modes ? calibration.mode_factors : calibration.visibility
        O._spectral_synthesis_accumulate!(style, owner, fields, coherence, calibration, Val(mode))
    end
    function poison!()
        fill!(packed, Complex{T}(NaN, NaN))
        fill!(output, T(NaN))
    end
    label = "spectral $T $mode $shape strided=$strided table=$table"
    B._with_prepared_device_execution_context(context) do
        measure(label, context, () -> O.synthesize_spectrum!(owner), candidate, (packed, output),
            poison!, () -> (inputs[end] .*= T(0.25)); repeats=2)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    @testset "GPU launch review $backend_name" begin
        table = "table" in ARGS
        !table && sample_benchmark()
        for T in (Float32, Float64), mode in (:coherent_modes, :path_pairs)
            spectral_benchmark(T, mode, (127, 129); table)
        end
        spectral_benchmark(Float32, :coherent_modes, (17, 19); strided=true, table)
    end
end
