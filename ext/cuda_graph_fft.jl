# Route every supported FFT family through its existing layout constructor.
# Equal operator keys in one graph share a decision, never plan resources.
function _cached_layout(build, measure, layouts::_GraphLayouts, key)
    axes = @lock layouts.lock begin
        layouts.observed[key] = get(layouts.requested, key, false)
    end
    return build(axes)
end

function _build_fft_graph(build, requested)
    layouts = _GraphLayouts(ReentrantLock(), requested, Dict{String,Bool}())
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

function _search_fft_graph(build, reset!, replay!, validate, native)
    baseline = native.layouts
    names = sort!(collect(keys(baseline)))
    transposed = Dict(key => true for key in names)
    best = _compare_graphs!(reset!, replay!, validate, native,
        _require_fft_graph(build, transposed))
    length(names) == 1 && return best.layouts
    # Exhaust both mixed cases for two keys. For larger graphs, take one
    # coordinate sweep from the faster uniform layout to bound capture cost.
    for key in names
        proposal = copy(length(names) == 2 ? baseline : best.layouts)
        proposal[key] = !proposal[key]
        best = _compare_graphs!(reset!, replay!, validate, best,
            _require_fft_graph(build, proposal))
    end
    return best.layouts
end

function Backends.prepare_fft_graph(build, replay!, validate, ::Backends.CUDABackend;
        reset! = identity, cache_path::Union{Nothing,AbstractString}=nothing,
        graph_key::AbstractString="")
    path = isnothing(cache_path) ? nothing : abspath(cache_path)
    !isnothing(path) && isempty(strip(graph_key)) &&
        throw(ArgumentError("graph_key is required for cached graph tuning"))
    prefix = string("graph-v1|", bytes2hex(codeunits(graph_key)), '|')
    requested = Dict{String,Bool}()
    if !isnothing(path)
        choices = _read_choices(path)
        for (key, axes) in choices.axes
            startswith(key, prefix) && (requested[chopprefix(key, prefix)] = axes)
        end
    end
    first = _build_fft_graph(build, requested)
    first.layouts == requested && return first.owner
    # A partial hit cannot stand in for an all-native baseline.
    native = any(values(first.layouts)) ?
        _require_fft_graph(build, Dict(key => false for key in keys(first.layouts))) : first
    selected = _search_fft_graph(build, reset!, replay!, validate, native)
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
