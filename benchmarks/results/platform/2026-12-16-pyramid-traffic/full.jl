include("../2026-12-16-rocfft-mask/full/replay.jl")

function check_planes(store, fields)
    n = size(fields, 1)
    scale = W.pyramid_bfft_amplitude_scale(Float32, n)
    planes = Array(store.planes)
    @assert size(planes) == size(fields)
    for k in axes(fields, 3)
        expected = abs2.(view(fields, :, :, k) .* scale)
        @assert expected == view(planes, :, :, k)
    end
end

function trial_store(timing, checks, root, target)
    println("Preparing ", root)
    flush(stdout)
    # Recapture only the control. The candidate uses production dispatch.
    control = recapture(configured_graph(root, target), ComplexRate)
    prepared = @timed configured_graph(root, target)
    combined = prepared.value
    batch = pyramid_owner(combined).prepared.workspace.modulation_batch
    store = batch.fft_workspace.callbacks.intensity
    @assert !isnothing(store)
    println(basename(root), " second graph preparation ", prepared.time, " s, ",
        prepared.bytes, " host bytes, ", prepared.compile_time, " s compilation")
    @show size(batch.field_stack) size(batch.pupil_phase)
    if isdefined(W, :_pyramid_batch_storage)
        @show W._pyramid_batch_storage(batch)
    end
    compare!(timing, checks, basename(root), (; control, combined), store)
end

run_graphs(first(ARGS), ARGS[2:end], trial_store)
