include("../2026-12-16-rocfft-mask/full/replay.jl")
using KernelAbstractions: @kernel, @index
const fftlib = AMDGPU.rocFFT
include("stores.jl")

# Retain the code, addresses, plan and aliased spectrum through the last replay.
function prepare_store(batch)
    n = size(batch.field_stack, 1)
    functions = stores(n)
    stack = batch.field_stack
    spectrum = batch.fft_workspace.tiled.field_stack
    src = Ref{Ptr{Cvoid}}(pointer(stack))
    dst = Ref{Ptr{Cvoid}}(pointer(spectrum))
    inverse = inverse_axis(stack, functions.load, src, functions.intensity, dst)
    planes = reshape(view(reinterpret(Float32, vec(spectrum)), 1:length(stack)),
        n^2, batch.batch_size)
    return (; functions, src, dst, inverse, planes)
end

struct StoreRate{O,S}
    owner::O
    store::S
end

# Only the last inverse axis and its consumer change during capture.
AG.enqueue_captured_graph_node!(node::StoreRate) =
    enqueue_rate!(node.owner, node, Backends.enqueue_fft_plan!)

function W._pyramid_fft_mask_bfft!(ws::AMD.ROCPyramidFFT, batch, mask, style,
        node::StoreRate, execute!)
    modified = (; field_stack=batch.field_stack, fft_plan=batch.fft_plan,
        bfft_plan=node.store.inverse)
    return W._pyramid_fft_mask_bfft!(ws, modified, mask, style,
        Backends.launch_kernel_async!, execute!)
end

function (node::StoreRate)(style, kernel, args...; ndrange)
    if kernel === W.pyramid_modulation_batch_intensity_kernel!
        out, _, _, first_point = args
        return Backends.launch_kernel_async!(style, sum_planes!, out,
            node.store.planes, first_point; ndrange=length(out))
    end
    return Backends.launch_kernel_async!(style, kernel, args...; ndrange)
end

AG.reset_graph_node!(node::StoreRate) = AG.reset_graph_node!(node.owner)

function check_planes(store, fields)
    n = size(fields, 1)
    scale = W.pyramid_bfft_amplitude_scale(Float32, n)
    planes = Array(store.planes)
    for k in axes(fields, 3)
        expected = abs2.(view(fields, :, :, k) .* scale)
        @assert vec(expected) == view(planes, :, k)
    end
end

function trial_store(timing, checks, root, target)
    println("Preparing ", root)
    flush(stdout)
    control = configured_graph(root, target)
    candidate = configured_graph(root, target)
    batch = pyramid_owner(candidate).prepared.workspace.modulation_batch
    store = Backends._with_prepared_device_execution_context(candidate.context) do
        prepare_store(batch)
    end
    GC.@preserve store begin
        combined = recapture(candidate, owner -> StoreRate(owner, store))
        compare!(timing, checks, basename(root), (; control, combined), store)
    end
end

run_graphs(first(ARGS), ARGS[2:end], trial_store)
