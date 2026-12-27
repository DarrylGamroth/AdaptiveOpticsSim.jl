# Compare the continuous pre-detector product and the noisy closed loop.
# No timings from this exploratory sweep are used to accept a decision.
include("../instruments/cuda_reuse.jl")

function dx_layouts(spec)
    plans = prepare_layout(spec, 32, CU._LayoutMap()).layouts
    key = only(filter(CU._supports_packing, collect(keys(plans))))
    proposals = Dict{String,CU._LayoutMap}()
    for layout in CU._packed_layouts(key)
        layout isa CU.DxPyramidFFT || continue
        requested = copy(plans)
        requested[key] = layout
        proposals[CU._layout_name(layout)] = requested
    end
    return proposals
end

function explore_native(folder, spec, digest, layouts)
    history = nothing
    rates = Matrix{Float32}[]
    for mode in ("whole", "intensity", "endpoints", sort!(collect(keys(layouts)))...)
        begin_pool!()
        loop = try
            if haskey(layouts, mode)
                prepared = prepare_layout(spec, 32, layouts[mode])
                @assert prepared.layouts == layouts[mode]
                node = AlgorithmGraphs.prepared_graph_node(prepared.owner.plant.graph, Val(:pwfs))
                ws = node.prepared.workspace.modulation_batch.fft_workspace
                @assert ws isa CU.DxWorkspace
                prepared.owner
            else
                build_loop(spec, mode)
            end
        catch err
            err isa CU.NativeCallbackUnavailable || rethrow()
            @info "Callback unavailable" mode
            continue
        end
        sensor = AlgorithmGraphs.prepared_graph_node(loop.plant.graph, Val(:pwfs))
        rate = sensor.prepared.output.values
        relative = 0.0
        for i in 1:8
            fill!(rate, Float32(NaN))
            fence!()
            device_frames!(loop, i:i)
            sample = Array(rate)
            @assert all(isfinite, sample) && maximum(sample) > 0
            if isnothing(history)
                push!(rates, sample)
            else
                relative = max(relative, norm(sample - rates[i]) / norm(rates[i]))
            end
        end
        device_frames!(loop, 9:FRAMES)
        fence!()
        actual = history_digest(loop.history)
        diff = disagreement(loop.history, history)
        stats = quantiles(Base.diff(loop.stamps[9:end]))
        row = (; mode, actual, valid=actual == digest, relative, diff.mismatch,
            diff.product, peak=peak_used(), stats...)
        record!(joinpath(folder, "native.csv"), row)
        println(row)
        flush(stdout)
        if isnothing(history)
            @assert actual == digest
            history = loop.history
        end
    end
    return nothing
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    _, root, folder, refs = ARGS
    ispath(folder) && error("use an unused output directory")
    mkpath(folder)
    name, hash = last(CASES)
    spec = inputs_for(joinpath(root, name), hash)
    digest = read(joinpath(refs, name * ".sha256"), String)
    layouts = if get(ENV, "REVOLT_MATHDX", "0") == "1"
        import MathDx
        dx_layouts(spec)
    else
        Dict{String,CU._LayoutMap}()
    end
    explore_native(folder, spec, digest, layouts)
end
