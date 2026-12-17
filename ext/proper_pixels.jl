# Check the same intensity value that Proper writes, including pixels
# outside the detector. The pixel node still owns the completion status.
struct CheckedIntensity{A}
    failure::A
end
Adapt.@adapt_structure CheckedIntensity

@inline (op::CheckedIntensity)(field) = AOG._record_pixel_flux!(op.failure, abs2(field))

function _finish_optical_train!(wavefront, output, op::CheckedIntensity)
    fill!(op.failure, UInt32(0))
    # Use Proper's full-plane gather so odd and even grids retain the exact
    # prop_end! origin, precision and ordering.
    return Proper._copy_centered!(output, wavefront.field, op, 1, 1)
end

function _check_train_output(train::OpticalTrainOwner, pixels)
    for node in pixels
        pixel = node.owner
        if pixel.input === train.output
            return OpticalTrainOwner(train.plan, train.workspace, train.pupil_opd,
                train.pupil_amplitude, train.output, train.surfaces,
                CheckedIntensity(pixel.validation.device))
        end
    end
    return train
end

function _check_train_output(owner::RuntimeOPDTrainOwner, pixels)
    train = _check_train_output(owner.train, pixels)
    return RuntimeOPDTrainOwner(train, owner.interpolation, owner.inputs, owner.entrance)
end

function _check_train_output(owner::SharedOpticalTrainOwner, pixels)
    branches = map(owner.branches) do branch
        merge(branch, (; owner=_check_train_output(branch.owner, pixels)))
    end
    return SharedOpticalTrainOwner(owner.prefix, branches, owner.geometry,
        owner.inputs, owner.validation)
end

function _with_owner(node::AOG.PreparedGraphNode{Name}, owner) where {Name}
    return AOG.PreparedGraphNode{Name,typeof(owner),typeof(node.inputs),
        typeof(node.outputs),typeof(node.parameters)}(
        owner, node.inputs, node.outputs, node.parameters)
end

# Restrict the handoff to a captured optical producer followed exclusively
# by terminal pixel integrators. Each private output must have one reader.
const CameraTrain = Union{OpticalTrainOwner,RuntimeOPDTrainOwner,SharedOpticalTrainOwner}
const PixelNode = AOG.PreparedGraphNode{Name,<:AOG._PixelIntegrationOwner} where {Name}

function AOG._prepare_output_nodes(nodes::Tuple{<:AOG.PreparedGraphNode{Name,<:CameraTrain},
        PixelNode,Vararg{PixelNode}}, definition, ::AOG.CapturedGraphExecution) where {Name}
    root = first(nodes)
    pixels = Base.tail(nodes)
    length(definition.links) == length(pixels) || return nodes
    for link in definition.links
        AOG._node_name(link.source) === Name || return nodes
        AOG.GraphCore._sole_direct_consumer(definition, link.source) === link.destination ||
            return nodes
    end
    # Never skip validation for a separately staged input.
    for node in pixels
        any(output -> output === node.owner.input, root.outputs) || return nodes
    end
    checked = _check_train_output(root.owner, pixels)
    consumers = map(pixels) do node
        p = node.owner
        v = p.validation
        validation = AOG._PixelIntegrationValidation(v.device, v.host, v.context, true)
        _with_owner(node, AOG._PixelIntegrationOwner(p.plan, p.input, p.output, validation))
    end
    return (_with_owner(root, checked), consumers...)
end
