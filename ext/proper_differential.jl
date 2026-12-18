# The private train owns its entrance buffers and propagation workspace.
struct DifferentialIntensity{T,O,P,F}
    train::O
    pixels::P
    opd::Matrix{T}
    amplitude::Matrix{T}
    reference::F
    perturbation::F
end

_differential_output(train, ::Nothing) = train.output
_differential_output(train, pixels) = pixels.output
Base.size(owner::DifferentialIntensity) = size(_differential_output(owner.train, owner.pixels))

function AOG.prepare_differential_intensity(definition::AOG.AlgorithmGraphDefinition)
    nodes = definition.nodes
    n = length(nodes)
    n in (1, 2) && length(definition.inputs) == 2 &&
        length(definition.outputs) == 1 && length(definition.links) == n - 1 &&
        isempty(definition.delayed_links) && isempty(definition.parameters) &&
        all(input -> input.values isa Matrix, definition.inputs) ||
        throw(AOG.AlgorithmGraphError("expected a fixed two-input CPU optical train"))
    count(node -> AOG._node_type(node) <: OpticalTrainNode, nodes) == 1 &&
        count(node -> AOG._node_type(node) <: AOG.PixelIntegrationNode, nodes) == n - 1 ||
        throw(AOG.AlgorithmGraphError("expected one optical train and optional pixel integration"))
    graph = AOG.prepare_algorithm_graph(deepcopy(definition); target=Backends.HostComputeDevice())
    train = first(values(graph.nodes)).owner
    train isa OpticalTrainOwner && train.plan.output_quantity === Val(:intensity) ||
        throw(AOG.AlgorithmGraphError("expected scalar intensity without live OPD inputs"))
    pixels = n == 1 ? nothing : last(values(graph.nodes)).owner
    detector = _differential_output(train, pixels)
    (pixels === nothing || pixels.input === train.output) &&
        AOG.graph_output(graph, only(keys(graph.outputs))) === detector ||
        throw(AOG.AlgorithmGraphError("expected the terminal optical intensity output"))
    return _prepare_differential(train, pixels)
end

function _prepare_differential(train, pixels)
    opd, amplitude = train.pupil_opd, train.pupil_amplitude
    !Base.mightalias(opd, amplitude) && all(isfinite, opd) &&
        all(x -> isfinite(x) && x >= 0, amplitude) ||
        throw(ArgumentError("expected independent, finite pupil arrays and nonnegative amplitude"))
    field = similar(train.workspace.wavefront.field)
    _propagate_train_field!(train, train.workspace.execution)
    Proper.prop_end!(field, train.workspace.wavefront; noabs=true)
    all(isfinite, field) || throw(ArgumentError("nonfinite reference field"))
    return DifferentialIntensity(train, pixels, copy(opd), copy(amplitude), field, similar(field))
end

function AOG.differential_intensity!(out::Matrix{T}, owner::DifferentialIntensity{T},
        delta_opd::Matrix{T}) where {T}
    size(delta_opd) == size(owner.opd) && size(out) == size(owner) ||
        throw(DimensionMismatch("pupil or detector dimensions changed"))
    Base.mightalias(out, delta_opd) && throw(ArgumentError("output aliases OPD increment"))
    train = owner.train
    scale = π / (train.plan.wavelength_um * 1e-6)
    # exp(iφ) - 1 = i * 2sin(φ/2) * exp(iφ/2). Retain the i for the cross term.
    for i in eachindex(delta_opd)
        d = delta_opd[i]
        phase = scale * d
        isfinite(phase) || throw(ArgumentError("nonfinite OPD phase increment"))
        train.pupil_opd[i] = owner.opd[i] + d / 2
        train.pupil_amplitude[i] = owner.amplitude[i] * (2 * sin(phase))
        isfinite(train.pupil_opd[i]) && isfinite(train.pupil_amplitude[i]) ||
            throw(ArgumentError("nonfinite perturbed pupil"))
    end
    _propagate_train_field!(train, train.workspace.execution)
    b = owner.perturbation
    Proper.prop_end!(b, train.workspace.wavefront; noabs=true)
    change = train.output
    @. change = abs2(b) - 2 * imag(conj(owner.reference) * b)
    all(isfinite, change) || throw(ArgumentError("nonfinite intensity change"))
    if owner.pixels !== nothing
        pixels = owner.pixels
        AOG._integrate_signed_pixels!(pixels.output, change, pixels.plan)
        all(isfinite, pixels.output) || throw(ArgumentError("nonfinite integrated change"))
    end
    return copyto!(out, _differential_output(train, owner.pixels))
end
