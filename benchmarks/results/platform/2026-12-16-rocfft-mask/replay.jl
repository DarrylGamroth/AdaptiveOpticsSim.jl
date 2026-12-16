include("masked_inverse.jl")
using AdaptiveOpticsSim: Optics, WavefrontSensors
using FFTW, LinearAlgebra, Statistics
using AMDGPU: ROCArray, HIP

const W = WavefrontSensors

# An asymmetric pupil and phase mask expose a wrong sign, axis swap or
# conjugation. The notch also tests a non-unit transmission.
function inputs(::Type{T}, n, width, count) where {T}
    x = range(-1, 1; length=width)
    pupil = Complex{T}[hypot(i, j) < 1 ? cispi(i^2 + 0.3j) : 0 for i in x, j in x]
    p = Optics.CircularModulation(2; samples=count, phase_offset_rad=0.31, T)
    m = Optics.prepare_separable_focal_plane_modulation(p, width, pupil, T)
    phasor = W.build_pyramid_phasor!(Matrix{Complex{T}}(undef, n, n))
    f = range(-1, 1; length=n)
    mask = Complex{T}[i > 0.7 && j < -0.4 ? 0 :
        cispi(-width * (abs(i) + abs(j)) / 4 + 0.25i - 0.125j) for i in f, j in f]
    return (; pupil, phases=(m.axis_1_factors, m.axis_2_factors),
        weights=collect(m.amplitude_weights), phasor, mask)
end

function prepare(x)
    n, width = size(x.mask, 1), size(x.pupil, 1)
    count = length(x.weights)
    field_stack = AMDGPU.zeros(eltype(x.pupil), n, n, count)
    fft_plan, bfft_plan, ws = W._prepare_pyramid_transpose_fft(field_stack, width)
    batch = (; field_stack, fft_plan, bfft_plan, batch_size=count)
    out = AMDGPU.zeros(eltype(x.weights), n, n)
    return (; ws, batch, out, width, pupil=ROCArray(x.pupil),
        phases=map(ROCArray, x.phases), weights=ROCArray(x.weights),
        phasor=ROCArray(x.phasor), mask=ROCArray(x.mask))
end

function propagate!(p, ::Nothing, style)
    W._pyramid_fft_mask_bfft!(p.ws, p.batch, p.mask, style,
        Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
end

function propagate!(p, inverse::CallbackFFT, style)
    ws, batch = p.ws, p.batch
    launch = Backends.launch_kernel_async!
    execute = Backends.enqueue_fft_plan!
    Backends._transform_transposed!(ws.field_stack, ws.forward_input,
        (batch.fft_plan, ws.fft_plan), style, launch, execute, ws.padding)
    # The first inverse axis reads M(fx, fy) F(fx, fy) in (fy, fx) storage.
    Backends._transform_transposed!(batch.field_stack, ws.field_stack,
        (inverse, batch.bfft_plan), style, launch, execute)
end

function submit!(p, operation)
    style = Backends.execution_style(p.out)
    input = p.ws.forward_input
    Backends.launch_kernel_async!(style, W.pyramid_modulation_batch_kernel!,
        input, p.pupil, p.phases, p.weights, p.phasor, p.ws.padding, p.width, 1;
        ndrange=size(input))
    propagate!(p, operation, style)
    scale = W.pyramid_bfft_amplitude_scale(eltype(p.out), size(p.out, 1))
    Backends.launch_kernel_async!(style, W.pyramid_modulation_batch_intensity_kernel!,
        p.out, p.batch.field_stack, scale, 1; ndrange=size(p.out))
end

function capture(p, operation)
    submit!(p, operation)
    AMDGPU.synchronize()
    graph = HIP.capture(() -> submit!(p, operation))
    count = Ref{Csize_t}(0)
    HIP.hipGraphGetNodes(graph, C_NULL, count)
    nodes = Vector{HIP.hipGraphNode_t}(undef, count[])
    HIP.hipGraphGetNodes(graph, nodes, count)
    kind = Ref{HIP.hipGraphNodeType}()
    for node in nodes
        HIP.hipGraphNodeGetType(node, kind)
        @assert kind[] == HIP.hipGraphNodeTypeKernel
    end
    return (; p, operation, graph, executable=HIP.instantiate(graph), kernels=length(nodes))
end

function replay!(g)
    GC.@preserve g begin
        HIP.launch(g.executable)
        AMDGPU.synchronize(AMDGPU.stream(); blocking=true)
    end
end

# CPU oracle uses untransposed, normalized 2-D transforms and explicitly
# padded fields. Only one plane at a time needs ComplexF64 scratch.
function errors(x, fields, image)
    n, width = size(image, 1), size(x.pupil, 1)
    offset = (n - width) ÷ 2
    pupil = offset .+ (1:width)
    expected = zeros(Float64, n, n)
    plane = zeros(ComplexF64, n, n)
    forward = plan_fft!(plane)
    backward = plan_ifft!(plane)
    field_error = 0.0
    for k in axes(fields, 3)
        fill!(plane, 0)
        for j in 1:width, i in 1:width
            a, b = pupil[i], pupil[j]
            plane[a, b] = ComplexF64(x.pupil[i, j]) * x.weights[k] *
                x.phases[1][i, k] * x.phases[2][j, k] * x.phasor[a, b]
        end
        forward * plane
        plane .*= x.mask
        backward * plane
        expected .+= abs2.(plane)
        actual = view(fields, :, :, k)
        field_error = max(field_error, norm(actual ./ Float64(n^2) .- plane) / norm(plane))
    end
    return (field_error, norm(image - expected) / norm(expected),
        abs(sum(Float64, image) / sum(expected) - 1))
end

function snapshot(g)
    p = g.p
    fill!(p.batch.field_stack, NaN)
    fill!(p.ws.field_stack, NaN)
    fill!(p.out, NaN)
    replay!(g)
    return Array(p.batch.field_stack), Array(p.out)
end

function validate(io, x, graphs)
    T = eltype(x.weights)
    tol = T === Float32 ? 5e-6 : 5e-13
    baseline = snapshot(graphs.separate)
    for (name, graph) in pairs(graphs)
        fields, image = snapshot(graph)
        relative = errors(x, fields, image)
        @assert maximum(relative) < tol
        delta = (norm(fields - baseline[1]) / norm(baseline[1]),
            norm(image - baseline[2]) / norm(baseline[2]))
        @assert maximum(delta) < tol
        @assert fields == baseline[1] && image == baseline[2]
        copyto!(graph.p.pupil, x.pupil ./ T(2))
        f, y = snapshot(graph)
        @assert isapprox(f, fields ./ T(2); rtol=tol)
        @assert isapprox(y, image ./ T(4); rtol=tol)
        copyto!(graph.p.pupil, x.pupil)
        @assert snapshot(graph) == (fields, image)
        println(io, join((T, size(image, 1), size(x.pupil, 1), length(x.weights),
            name, graph.kernels, relative..., delta...), ','))
        flush(io)
    end
end

function queues()
    root = "/sys/class/kfd/kfd/proc"
    total = 0
    for process in readdir(root; join=true)
        for q in readdir(joinpath(process, "queues"); join=true)
            total += parse(Int, read(joinpath(q, "type"), String)) == 0
        end
    end
    return total
end

function block!(times, graph)
    for i in eachindex(times)
        start = time_ns()
        replay!(graph)
        times[i] = time_ns() - start
    end
end

function measure(io, graph, name, block, times, expected_queues)
    p = graph.p
    @assert queues() == expected_queues
    stats = AMDGPU.memory_stats()
    stamp = stats.last_updated
    calls, bytes = AMDGPU.alloc_stats.alloc_count, AMDGPU.alloc_stats.alloc_bytes
    host = @allocated block!(times, graph)
    device = AMDGPU.alloc_stats.alloc_bytes - bytes
    events = AMDGPU.alloc_stats.alloc_count - calls
    refresh = stamp != stats.last_updated
    @assert queues() == expected_queues
    @assert iszero(device) && iszero(events) && (iszero(host) || refresh)
    println(io, join((eltype(p.out), size(p.out, 1), name, block, expected_queues,
        host, device, events, refresh, times...), ','))
    flush(io)
    println(name, " ", block, " ", median(times)/1e6, " ms, ", host, " host bytes")
    flush(stdout)
end

mask_variants(p, inverse) = (nothing, inverse)

function trial(variants, checks, timing, context, T, n, width, count)
    x = inputs(T, n, width, count)
    Backends._with_prepared_device_execution_context(context) do
        p = prepare(x)
        inverse = masked_inverse(p.ws.field_stack, ROCArray(permutedims(x.mask)))
        separate, callback = variants(p, inverse)
        # Stress the gap between registration and the very first submission.
        GC.gc(true)
        graphs = (; separate=capture(p, separate), callback=capture(p, callback))
        @assert graphs.callback.kernels + 1 == graphs.separate.kernels
        validate(checks, x, graphs)
        GC.gc()
        times = zeros(Int, 8)
        for graph in graphs
            block!(times, graph)
        end
        total = queues()
        @assert 0 < total <= 8
        for block in 1:8
            order = isodd(block) ? (:separate, :callback) : (:callback, :separate)
            for name in order
                measure(timing, graphs[name], name, block, times, total)
            end
        end
        @assert snapshot(graphs.callback) == snapshot(graphs.separate)
    end
end

const cases = ((Float32, 63, 17, 3), (Float64, 63, 17, 3),
    (Float32, 960, 240, 24), (Float64, 960, 240, 24))

function main(directory, variants=mask_variants, grids=cases)
    AMDGPU.allowscalar(false)
    FFTW.set_num_threads(1)
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == 1
    device = Backends.compute_device(AMDGPU.zeros(Float32, 1))
    context = Backends._prepare_device_execution_context(device)
    open(joinpath(directory, "accuracy.csv"), "w") do checks
        println(checks, "type,side,width,points,method,kernels,field_cpu,image_cpu,flux_cpu,field_separate,image_separate")
        open(joinpath(directory, "timing.csv"), "w") do timing
            println(timing, "type,side,method,block,queues,host_bytes,device_bytes,device_calls,refresh,",
                join(("ns$i" for i in 1:8), ','))
            for grid in grids
                trial(variants, checks, timing, context, grid...)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(only(ARGS))
end
