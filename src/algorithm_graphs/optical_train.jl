struct _OpticalTrainNode end

_requires_graph_capture(::Type{_OpticalTrainNode}, ::AcceleratorComputeDevice) = true

struct _OpticalTrainConfig{P<:Optics.AbstractPropagationPlan,T}
    plan::P
    output_type::Type{T}
    input_schema::String
    output_schema::String
end

_train_output_type(::Type{Optics.ElectricField}, plan) =
    Optics.propagation_output_metadata(plan).numeric_type
_train_output_type(::Type{IntensityMap}, plan::Optics.FraunhoferPropagationPlan) =
    real(Optics.propagation_output_metadata(plan).numeric_type)
_train_output_type(::Type{IntensityMap}, plan) = throw(AlgorithmGraphError(
    "an optical train intensity output requires a terminal Fraunhofer stage"))

"""
    optical_train_node(name, plan_or_model; input_schema, output_schema, output=ElectricField)

Declare a monochromatic propagation node from a Fresnel, Fraunhofer or
optical train plan, or its prepared model. The definition retains the immutable
plan. Each graph preparation creates independent FFT resources and intermediate
fields on the plan's device.

Bind the incident complex samples to `:input`. The `:output` samples represent
a complex field, or focal intensity with `output=IntensityMap`. Link one relay
output to multiple inputs to share its propagation within a frame.

Direct and delayed links between train nodes require matching plane metadata.
For raw graph inputs, initial delay samples and links to other node types,
the caller supplies samples consistent with the declared plane and schema.
Native Fresnel and Fraunhofer stages share the graph completion boundary.
Accelerator graphs containing an optical train require full-frame capture.
CUDA and AMDGPU support native Fresnel and Fraunhofer trains.
"""
optical_train_node(name::Symbol, model::Optics.AbstractPropagationModel; kwargs...) =
    optical_train_node(name, Optics.propagation_plan(model); kwargs...)

function optical_train_node(name::Symbol, plan::Optics.AbstractPropagationPlan;
        input_schema::AbstractString, output_schema::AbstractString,
        output::Union{Type{Optics.ElectricField},Type{IntensityMap}}=Optics.ElectricField)
    input = Optics.propagation_input_metadata(plan)
    Optics._require_coherent_field(input.coherence)
    Optics.electric_field_wavelength(input.spectral)
    (input.normalization == Optics.UnspecifiedNormalization() ||
        input.spatial_measure == Optics.UnspecifiedSpatialMeasure()) &&
        throw(AlgorithmGraphError("an optical train requires declared field units and spatial measure"))
    T = _train_output_type(output, Optics._terminal_plan(plan))
    config = _OpticalTrainConfig(plan, T, String(input_schema), String(output_schema))
    return algorithm_node(name, _OpticalTrainNode, config)
end

function graph_node_ports(::Type{_OpticalTrainNode}, config::_OpticalTrainConfig)
    input = Optics.propagation_input_metadata(config.plan)
    output = Optics.propagation_output_metadata(config.plan)
    return (graph_port_contract(:input, :input, :data, input.numeric_type,
            input.dimensions, config.input_schema, :column_major),
        graph_port_contract(:output, :output, :data, config.output_type,
            output.dimensions, config.output_schema, :column_major))
end

function _validate_link_binding(link, source::_OpticalTrainConfig, _,
        destination::_OpticalTrainConfig, _)
    Optics.propagation_output_metadata(source.plan) ==
        Optics.propagation_input_metadata(destination.plan) || throw(AlgorithmGraphError(
        "optical plane metadata differ between $(_node_name(link.source)) and $(_node_name(link.destination))"))
    return nothing
end

struct _OpticalTrainOwner{I,O,M}
    input::I
    output::O
    model::M
end

_train_output(metadata, values::AbstractMatrix{<:Complex}) = Optics.ElectricField(metadata, values)
_train_output(metadata, values::AbstractMatrix{<:AbstractFloat}) =
    Optics._fraunhofer_intensity_map(metadata, values)

function prepare_graph_node(::Type{_OpticalTrainNode}, config::_OpticalTrainConfig,
        ::NamedTuple{()}, inputs::NamedTuple{(:input,)}, outputs::NamedTuple{(:output,)},
        ::NamedTuple{()}, target)
    input = Optics.ElectricField(Optics.propagation_input_metadata(config.plan), inputs.input)
    output = _train_output(Optics.propagation_output_metadata(config.plan), outputs.output)
    model = Optics._prepare_optical_train(input, output, config.plan)
    return _OpticalTrainOwner(input, output, model)
end

function step_graph_node!(owner::_OpticalTrainOwner)
    Optics.propagate!(owner.output, owner.input, owner.model)
    return nothing
end

const _EnqueueableTrainOwner = _OpticalTrainOwner{<:Any,<:Any,<:Optics._EnqueueableTrain}

function enqueue_graph_node!(owner::_EnqueueableTrainOwner)
    Optics._enqueue_optical_train!(owner.output, owner.input, owner.model)
    return nothing
end

_train_capture_capability(backend) = GraphNodeCaptureUnsupported()
_train_capture_capability(::Backends.AMDGPUBackend) = GraphNodeCaptureSafe()
_train_capture_capability(::Backends.CUDABackend) = GraphNodeCaptureSafe()
graph_node_capture_capability(owner::_EnqueueableTrainOwner) =
    _train_capture_capability(owner.input.metadata.backend)

function reset_graph_node!(owner::_OpticalTrainOwner)
    fill!(owner.output.values, zero(eltype(owner.output.values)))
    return nothing
end
