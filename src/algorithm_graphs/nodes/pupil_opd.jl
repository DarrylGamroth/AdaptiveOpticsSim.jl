"""Compose uncompensated pupil optical path difference with the mirror contribution."""
struct PupilOPDCompositionNode{T<:AbstractFloat} end

"""Construction values for one additive pupil-OPD composition node."""
struct PupilOPDCompositionNodeConfig
    resolution::Int
    uncompensated_opd_schema::String
    surface_opd_schema::String
    pupil_opd_schema::String

    function PupilOPDCompositionNodeConfig(
        resolution::Integer,
        uncompensated_opd_schema::AbstractString,
        surface_opd_schema::AbstractString,
        pupil_opd_schema::AbstractString,
    )
        resolution isa Bool && throw(AlgorithmGraphError(
            "pupil-OPD composition resolution must be an integer, not Bool",
        ))
        0 < resolution <= typemax(Int) || throw(AlgorithmGraphError(
            "pupil-OPD composition resolution must be positive and fit the " *
            "host index range",
        ))
        schemas = (
            uncompensated_opd_schema,
            surface_opd_schema,
            pupil_opd_schema,
        )
        all(schema -> !isempty(schema), schemas) || throw(AlgorithmGraphError(
            "pupil-OPD composition scientific schemas must not be empty",
        ))
        return new(
            Int(resolution),
            String(uncompensated_opd_schema),
            String(surface_opd_schema),
            String(pupil_opd_schema),
        )
    end
end

"""
    pupil_opd_composition_node(name; resolution, uncompensated_opd_schema,
                               surface_opd_schema, pupil_opd_schema,
                               T=Float32)

Declare one same-grid additive optical-path operation. Each step adds one
complete deformable-mirror surface OPD to the uncompensated pupil OPD and
publishes one complete pupil-plane OPD map. The node does not infer surface
sign, path placement, conjugation, resampling, or command timing.

A private sum feeding only the next composition's `uncompensated_opd` can
be evaluated there in the original addition order. Published, delayed,
shared and explicitly grouped sums keep their own storage.
"""
function pupil_opd_composition_node(
    name::Symbol;
    resolution::Integer,
    uncompensated_opd_schema::AbstractString,
    surface_opd_schema::AbstractString,
    pupil_opd_schema::AbstractString,
    T::Type{<:AbstractFloat}=Float32,
)
    config = PupilOPDCompositionNodeConfig(
        resolution,
        uncompensated_opd_schema,
        surface_opd_schema,
        pupil_opd_schema,
    )
    return algorithm_node(
        name,
        PupilOPDCompositionNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{PupilOPDCompositionNode{T}},
    config::PupilOPDCompositionNodeConfig,
) where {T}
    format(name, direction, schema) = graph_port_contract(
        name,
        direction,
        :data,
        T,
        (config.resolution, config.resolution),
        schema,
        :column_major,
    )
    return (
        format(
            :uncompensated_opd,
            :input,
            config.uncompensated_opd_schema,
        ),
        format(:surface_opd, :input, config.surface_opd_schema),
        format(:pupil_opd, :output, config.pupil_opd_schema),
    )
end

# A private sum is a reference to its input bindings until preparation
# reaches the next addition. No intermediate plane or kernel is needed.
struct _DeferredOPDSum <: GraphCore.AbstractDeferredOutput
    name::Symbol
end

function GraphCore._deferred_outputs(::Type{PupilOPDCompositionNode{T}}, name,
        definition) where {T}
    source = AlgorithmPortReference{name,:pupil_opd}()
    dest = GraphCore._sole_direct_consumer(definition, source)
    isnothing(dest) && return nothing
    _port_name(dest) === :uncompensated_opd || return nothing
    for node in definition.nodes
        _node_name(node) === _node_name(dest) || continue
        _node_type(node) === PupilOPDCompositionNode{T} || return nothing
        return (pupil_opd=_DeferredOPDSum(name),)
    end
    return nothing
end

# Keep the left-associated tree ((atmosphere + mirror₁) + mirror₂) + …
# intact. A reduction or regrouping can change a small residual OPD.
function GraphCore._resolve_input(sum::_DeferredOPDSum, bindings)
    pupil = GraphCore._bound_value(bindings, sum.name, :uncompensated_opd, :input)
    surface = GraphCore._bound_value(bindings, sum.name, :surface_opd, :input)
    return Base.broadcasted(+, pupil, surface)
end

step_graph_node!(::_DeferredOPDSum) = nothing
reset_graph_node!(::_DeferredOPDSum) = nothing
graph_node_capture_capability(::_DeferredOPDSum) = GraphNodeCaptureSafe()

struct _PupilOPDCompositionOwner{Uncompensated,Surface,Output}
    uncompensated_opd::Uncompensated
    surface_opd::Surface
    pupil_opd::Output
end

function prepare_graph_node(
    ::Type{PupilOPDCompositionNode{T}},
    ::PupilOPDCompositionNodeConfig,
    ::NamedTuple{()},
    inputs::NamedTuple{(:uncompensated_opd,:surface_opd)},
    outputs::NamedTuple{(:pupil_opd,)},
    ::NamedTuple{()},
    target,
) where {T}
    outputs.pupil_opd isa _DeferredOPDSum && return outputs.pupil_opd
    return _PupilOPDCompositionOwner(
        inputs.uncompensated_opd,
        inputs.surface_opd,
        outputs.pupil_opd,
    )
end

@inline function step_graph_node!(owner::_PupilOPDCompositionOwner)
    @. owner.pupil_opd = owner.uncompensated_opd + owner.surface_opd
    return nothing
end

@inline graph_node_capture_capability(
    ::_PupilOPDCompositionOwner,
) = GraphNodeCaptureSafe()

@inline function reset_graph_node!(owner::_PupilOPDCompositionOwner)
    fill!(owner.pupil_opd, zero(eltype(owner.pupil_opd)))
    return nothing
end
