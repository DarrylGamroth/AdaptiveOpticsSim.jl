import ..Calibration: _combine_basis_async!

"""Expand modal coefficients into a sampled optical path difference map."""
struct ModalOPDExpansionNode{T<:AbstractFloat} end

"""Construction and graph-rebuild values for one modal OPD expansion node."""
struct ModalOPDExpansionNodeConfig
    pupil_rows::Int
    pupil_columns::Int
    mode_count::Int
    coefficients_schema::String
    opd_schema::String
    basis_schema::String
    pupil_support_schema::String

    function ModalOPDExpansionNodeConfig(
        pupil_rows::Integer,
        pupil_columns::Integer,
        mode_count::Integer,
        coefficients_schema::AbstractString,
        opd_schema::AbstractString,
        basis_schema::AbstractString,
        pupil_support_schema::AbstractString,
    )
        pupil_rows > 0 || throw(AlgorithmGraphError(
            "modal OPD pupil_rows must be greater than zero",
        ))
        pupil_columns > 0 || throw(AlgorithmGraphError(
            "modal OPD pupil_columns must be greater than zero",
        ))
        mode_count > 0 || throw(AlgorithmGraphError(
            "modal OPD mode_count must be greater than zero",
        ))
        schemas = (
            coefficients_schema,
            opd_schema,
            basis_schema,
            pupil_support_schema,
        )
        all(schema -> !isempty(schema), schemas) || throw(AlgorithmGraphError(
            "modal OPD scientific schemas must not be empty",
        ))
        return new(
            Int(pupil_rows),
            Int(pupil_columns),
            Int(mode_count),
            String(coefficients_schema),
            String(opd_schema),
            String(basis_schema),
            String(pupil_support_schema),
        )
    end
end

"""
    modal_opd_expansion_node(name; pupil_rows, pupil_columns, mode_count,
                             coefficients_schema, opd_schema, basis_schema,
                             pupil_support_schema, T=Float32)

Declare one stateless graph node around the native AOS modal OPD expansion.
The graph supplies the modal basis and pupil support as explicit startup sparse
parameters.
"""
function modal_opd_expansion_node(
    name::Symbol;
    pupil_rows::Integer,
    pupil_columns::Integer,
    mode_count::Integer,
    coefficients_schema::AbstractString,
    opd_schema::AbstractString,
    basis_schema::AbstractString,
    pupil_support_schema::AbstractString,
    T::Type{<:AbstractFloat}=Float32,
)
    config = ModalOPDExpansionNodeConfig(
        pupil_rows,
        pupil_columns,
        mode_count,
        coefficients_schema,
        opd_schema,
        basis_schema,
        pupil_support_schema,
    )
    return algorithm_node(
        name,
        ModalOPDExpansionNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{ModalOPDExpansionNode{T}},
    config::ModalOPDExpansionNodeConfig,
) where {T}
    return (
        graph_port_contract(
            :coefficients,
            :input,
            :data,
            T,
            (config.mode_count,),
            config.coefficients_schema,
            :column_major,
        ),
        graph_port_contract(
            :opd,
            :output,
            :data,
            T,
            (config.pupil_rows, config.pupil_columns),
            config.opd_schema,
            :column_major,
        ),
        graph_port_contract(
            :basis,
            :input,
            :parameter,
            T,
            (config.pupil_rows, config.pupil_columns, config.mode_count),
            config.basis_schema,
            :column_major,
        ),
        graph_port_contract(
            :pupil_support,
            :input,
            :parameter,
            Bool,
            (config.pupil_rows, config.pupil_columns),
            config.pupil_support_schema,
            :column_major,
        ),
    )
end

struct _ModalOPDExpansionOwner{Plan,Coefficients,OPD}
    plan::Plan
    coefficients::Coefficients
    opd::OPD
end

function prepare_graph_node(
    ::Type{ModalOPDExpansionNode{T}},
    ::ModalOPDExpansionNodeConfig,
    ::NamedTuple{()},
    inputs::NamedTuple{(:coefficients,)},
    outputs::NamedTuple{(:opd,)},
    parameters::NamedTuple{(:basis,:pupil_support)},
    target,
) where {T}
    plan = ModalOPDExpansionPlan(parameters.basis, parameters.pupil_support)
    return _ModalOPDExpansionOwner(plan, inputs.coefficients, outputs.opd)
end

@inline function step_graph_node!(owner::_ModalOPDExpansionOwner)
    combine_basis!(owner.opd, owner.plan, owner.coefficients)
    return nothing
end

@inline _modal_opd_expansion_capture_capability(::AbstractComputeDevice) = GraphNodeCaptureUnsupported()
@inline _modal_opd_expansion_capture_capability(
    ::AcceleratorComputeDevice,
) = GraphNodeCaptureSafe()

@inline graph_node_capture_capability(owner::_ModalOPDExpansionOwner) =
    _modal_opd_expansion_capture_capability(compute_device(owner.opd))

@inline function _enqueue_modal_opd_expansion!(
    ::GraphNodeCaptureSafe,
    owner::_ModalOPDExpansionOwner,
)
    _combine_basis_async!(execution_style(owner.opd), owner.opd, owner.plan.basis,
        owner.coefficients, owner.plan.pupil_support)
    return nothing
end

@inline function _enqueue_modal_opd_expansion!(
    ::GraphNodeCaptureUnsupported,
    owner::_ModalOPDExpansionOwner,
)
    step_graph_node!(owner)
    return nothing
end

@inline function enqueue_graph_node!(owner::_ModalOPDExpansionOwner)
    _enqueue_modal_opd_expansion!(graph_node_capture_capability(owner), owner)
    return nothing
end

@inline reset_graph_node!(::_ModalOPDExpansionOwner) = nothing
