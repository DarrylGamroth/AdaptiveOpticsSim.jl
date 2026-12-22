# Route every supported FFT family through its existing layout constructor.
# Equal operator keys in one graph share a decision, never plan resources.
function _cached_layout(build, measure, layouts::_GraphLayouts, key)
    axes = @lock layouts.lock begin
        layouts.observed[key] = get(layouts.requested, key, false)
    end
    return build(axes)
end

function _build_fft_graph(build, requested)
    layouts = _GraphLayouts(ReentrantLock(), requested, _LayoutMap())
    owner = Backends.with(build, _tune_ffts => layouts)
    isempty(layouts.observed) && throw(ArgumentError("graph prepared no eligible CUDA FFTs"))
    return (; owner, layouts=layouts.observed)
end

function _require_fft_graph(build, requested)
    graph = _build_fft_graph(build, requested)
    graph.layouts == requested || throw(ArgumentError("FFT workload changed during graph search"))
    return graph
end

function _graph_sample!(reset!, replay!, graph)
    reset!(graph.owner)
    return @elapsed replay!(graph.owner)
end

function _validate_fft_graph(validate, graph)
    validate(graph.owner) === true || throw(ArgumentError("CUDA FFT graph validation failed"))
end

function _compare_graphs!(reset!, replay!, validate, incumbent, candidate)
    # Warm both owners before alternating synchronized wall-clock samples.
    sample!(graph) = _graph_sample!(reset!, replay!, graph)
    sample!(incumbent)
    sample!(candidate)
    _validate_fft_graph(validate, incumbent)
    _validate_fft_graph(validate, candidate)
    wins = _choose_fft!(sample!, incumbent, candidate, 21)
    # A bad reset or accumulating output can pass a single warm replay.
    _validate_fft_graph(validate, incumbent)
    _validate_fft_graph(validate, candidate)
    return wins ? candidate : incumbent
end

# Keep the original uniform and single-key trials as the common prefix.
# Layout dictionaries are never mutated after insertion into seen.
function _search_fft_layouts(compare, native, extra_trials)
    best = _search_binary_layouts(compare, native, extra_trials)
    # Compare packed execution with and without the store callback against
    # the current winner. Only supported layouts consume a graph trial.
    for key in sort!(filter(_supports_packing, collect(keys(native.layouts))))
        for fuse in (false, true)
            fuse && !_supports_mask_store(key) && continue
            proposal = _LayoutMap(best.layouts)
            proposal[key] = PackedForwardPyramidFFT(fuse)
            best = compare(best, proposal)
        end
    end
    return best.layouts
end

function _search_binary_layouts(compare, native, extra_trials)
    baseline = native.layouts
    names = sort!(collect(keys(baseline)))
    n = length(names)
    transposed = Dict(key => true for key in names)
    best = compare(native, transposed)
    n == 1 && return best
    seen = Set((baseline, transposed))
    for key in names
        proposal = copy(n == 2 ? baseline : best.layouts)
        proposal[key] = !proposal[key]
        proposal in seen && continue
        push!(seen, proposal)
        best = compare(best, proposal)
    end
    (n == 2 || iszero(extra_trials)) && return best

    # Enumerate only if the whole remaining space fits. Avoid computing
    # 2^n for large graphs, including ones wider than a machine word.
    if n < Sys.WORD_SIZE - 1 && (1 << n) - n - 2 <= extra_trials
        for mask in 1:((1 << n) - 2)
            proposal = Dict(key => isodd(mask >> (i - 1)) for (i, key) in enumerate(names))
            proposal in seen && continue
            best = compare(best, proposal)
        end
        return best
    end

    # _fft_key puts the operator before the first separator. Prioritize
    # forward/inverse pairs with the same geometry and device. Visit the
    # remaining pairs by increasing distance without storing a pair list.
    geometry = map(key -> last(split(key, '|'; limit=2)), names)
    for matched in (true, false), gap in 1:(n - 1), i in 1:(n - gap)
        (geometry[i] == geometry[i + gap]) == matched || continue
        proposal = copy(best.layouts)
        for key in (names[i], names[i + gap])
            proposal[key] = !proposal[key]
        end
        proposal in seen && continue
        push!(seen, proposal)
        best = compare(best, proposal)
        extra_trials -= 1
        iszero(extra_trials) && break
    end
    return best
end

function Backends.prepare_fft_graph(build, replay!, validate, ::Backends.CUDABackend;
        reset! = identity, cache_path::Union{Nothing,AbstractString}=nothing,
        graph_key::AbstractString="", extra_trials::Int=0)
    extra_trials >= 0 || throw(ArgumentError("extra_trials must be nonnegative"))
    path = isnothing(cache_path) ? nothing : abspath(cache_path)
    !isnothing(path) && isempty(strip(graph_key)) &&
        throw(ArgumentError("graph_key is required for cached graph tuning"))
    policy = iszero(extra_trials) ? "graph-v1" : "graph-v2-$extra_trials"
    prefix = string(policy, '|', bytes2hex(codeunits(graph_key)), '|')
    requested = _LayoutMap()
    if !isnothing(path)
        choices = _read_choices(path)
        for (key, axes) in choices.axes
            startswith(key, prefix) && (requested[chopprefix(key, prefix)] = axes)
        end
    end
    first = _build_fft_graph(build, requested)
    first.layouts == requested && return first.owner
    # A partial hit cannot stand in for an all-native baseline.
    native = any(!=(false), values(first.layouts)) ?
        _require_fft_graph(build, Dict(key => false for key in keys(first.layouts))) : first
    selected = _search_fft_layouts(native, extra_trials) do incumbent, proposal
        _compare_graphs!(reset!, replay!, validate, incumbent,
            _require_fft_graph(build, proposal))
    end
    result = _require_fft_graph(build, selected)
    if !isnothing(path)
        filter!(pair -> !startswith(pair.first, prefix), choices.axes)
        for (key, axes) in selected
            choices.axes[prefix * key] = axes
        end
        _save_choices(path, choices)
    end
    return result.owner
end
