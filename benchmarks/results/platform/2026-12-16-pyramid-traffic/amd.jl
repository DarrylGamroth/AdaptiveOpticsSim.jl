# Reuse the previous isolated inputs, capture, CPU oracle and allocation checks.
include("../2026-12-16-rocfft-mask/replay.jl")
using KernelAbstractions: @kernel, @index

const AMD = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)
const fftlib = AMDGPU.rocFFT

include("stores.jl")

function setup(x)
    n, width = size(x.mask, 1), size(x.pupil, 1)
    count = length(x.weights)
    stack = AMDGPU.zeros(ComplexF32, n, n, count)
    fft_plan, bfft_plan, ws = AMD._prepare_roc_pyramid_fft(stack, width)
    cb = ws.callbacks
    @assert !isnothing(cb)
    batch = (; field_stack=stack, fft_plan, bfft_plan, batch_size=count)
    mask = transpose(ROCArray(permutedims(x.mask)))
    functions = stores(n)
    dest = Ref{Ptr{Cvoid}}(pointer(stack))
    spectrum = ws.tiled.field_stack
    source = Ref{Ptr{Cvoid}}(pointer(parent(mask)))
    real_dest = Ref{Ptr{Cvoid}}(pointer(spectrum))
    transposed = inverse_axis(spectrum, cb.load_mask, source, functions.transpose, dest)
    last_axis = inverse_axis(stack, functions.load, dest, functions.intensity, real_dest)
    planes = reshape(view(reinterpret(Float32, vec(spectrum)), 1:length(stack)), n^2, count)
    compact = Optics._CenteringPhasor(Optics._fraunhofer_centering_phases(stack, n))
    return (; ws, batch, compact, out=AMDGPU.zeros(Float32, n, n), width, mask, planes,
        functions, dest, source, real_dest, transposed, last_axis,
        pupil=ROCArray(x.pupil), phases=map(ROCArray, x.phases), weights=ROCArray(x.weights),
        phasor=ROCArray(x.phasor))
end

function submit!(p, ::Val{mode}) where {mode}
    style = Backends.execution_style(p.out)
    launch = Backends.launch_kernel_async!
    execute = Backends.enqueue_fft_plan!
    ws = p.ws.tiled
    input = ws.forward_input
    phasor = mode === :compact ? p.compact : p.phasor
    launch(style, W.pyramid_modulation_batch_kernel!, input, p.pupil,
        p.phases, p.weights, phasor, ws.padding, p.width, 1; ndrange=size(input))
    batch = p.batch
    if mode === :transpose
        execute(input, batch.fft_plan)
        execute(ws.field_stack, p.ws.callbacks.forward)
        execute(ws.field_stack, p.transposed)
        execute(batch.field_stack, batch.bfft_plan)
    else
        if mode === :intensity
            batch = merge(batch, (; bfft_plan=p.last_axis))
        end
        W._pyramid_fft_mask_bfft!(p.ws, batch, p.mask, style, launch, execute)
    end
    if mode === :intensity
        launch(style, sum_planes!, p.out, p.planes, 1; ndrange=length(p.out))
    else
        scale = W.pyramid_bfft_amplitude_scale(eltype(p.out), size(p.out, 1))
        launch(style, W.pyramid_modulation_batch_intensity_kernel!,
            p.out, batch.field_stack, scale, 1; ndrange=size(p.out))
    end
end

function check!(g, fields, image, mode)
    p = g.p
    for scale in (0.5f0, 1f0)
        scale == 0.5f0 ? (p.pupil .*= 0.5f0) : (p.pupil .*= 2f0)
        fill!(p.out, NaN)
        fill!(p.batch.field_stack, NaN)
        fill!(p.ws.tiled.field_stack, NaN)
        replay!(g)
        actual = Array(p.out)
        ref = image .* scale^2
        err = norm(actual - ref) / norm(ref)
        flux = abs(sum(Float64, actual) / sum(Float64, ref) - 1)
        @assert max(err, flux) < 2e-6
        if mode === :intensity
            # The final inverse returns real values, so check every plane.
            values = Array(p.planes)
            expected = abs2.(reshape(fields, size(values)) .* (scale / length(image)))
            @assert isapprox(values, expected; rtol=2f-6)
        else
            @assert Array(p.batch.field_stack) == fields .* scale
        end
        println(mode, " ", scale, " relative image/flux errors ", (err, flux))
    end
end

function run_case(io, n, width, count, include_compact)
    x = inputs(Float32, n, width, count)
    p = setup(x)
    modes = include_compact ? (:control, :transpose, :intensity, :compact) :
        (:control, :transpose, :intensity)
    graphs = map(m -> capture(p, Val(m)), modes)
    println(n, " kernel counts ", map(g -> g.kernels, graphs))
    include_compact && @assert graphs[1].kernels == graphs[4].kernels
    @assert graphs[1].kernels == graphs[2].kernels + 1 == graphs[3].kernels
    replay!(graphs[1])
    fields, image = Array(p.batch.field_stack), Array(p.out)
    relative = errors(x, fields, image)
    @show relative
    @assert maximum(relative) < 5e-6
    GC.gc(true)
    times = zeros(Int, 8)
    for (g, mode) in zip(graphs, modes)
        check!(g, fields, image, mode)
        block!(times, g)
    end
    GC.gc(true)
    total = queues()
    orders = include_compact ?
        ((1, 2, 4, 3), (2, 3, 1, 4), (3, 4, 2, 1), (4, 1, 3, 2)) :
        ((1, 2, 3), (3, 2, 1), (2, 3, 1), (1, 3, 2), (3, 1, 2), (2, 1, 3))
    for (i, order) in enumerate(orders), j in order
        measure(io, graphs[j], modes[j], i, times, total)
    end
    for (g, mode) in zip(graphs, modes)
        check!(g, fields, image, mode)
    end
end

AMDGPU.allowscalar(false)
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
device = Backends.compute_device(AMDGPU.zeros(Float32, 1))
context = Backends._prepare_device_execution_context(device)
open(first(ARGS), "w") do io
    println(io, "type,side,method,block,queues,host_bytes,device_bytes,device_calls,refresh,",
        join(("ns$i" for i in 1:8), ','))
    grids = if "--shapes" in ARGS
        ((128, 63, 64), (192, 90, 32), (256, 120, 16), (512, 240, 4), (1024, 480, 1))
    elseif "--sizes" in ARGS
        ((128, 63, 8), (256, 120, 16), (384, 180, 16), (512, 240, 16),
            (640, 300, 16), (768, 360, 16))
    else
        ((96, 31, 3), (960, 240, 24), (1024, 480, 32))
    end
    for grid in grids
        Backends._with_prepared_device_execution_context(context) do
            run_case(io, grid..., "--compact" in ARGS)
        end
        GC.gc(true)
        AMDGPU.reclaim()
    end
end
