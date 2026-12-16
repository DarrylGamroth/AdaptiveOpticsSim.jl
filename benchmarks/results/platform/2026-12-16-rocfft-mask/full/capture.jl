# Recapture a second, independently prepared graph. Only the Pyramid
# adapter changes during recording. Both graphs use ordinary step_graph!.
include("../padding.jl")
using AdaptiveOpticsSim.AlgorithmGraphs
const AG = AlgorithmGraphs

struct CallbackRate{O,T}
    owner::O
    transform::T
end

function W._pyramid_fft_mask_bfft!(ws::W.PyramidTransposeFFTWorkspace,
        batch, mask, style, launch, op::PaddedTransform)
    @assert ws.forward_input === op.forward.source
    propagate!((; ws, batch), op, style)
    return nothing
end

# The package's enqueuer fixes the FFT function. Supply the benchmark
# transform to the same native-rate calculation and preserve output sampling.
function AG.enqueue_captured_graph_node!(node::CallbackRate)
    owner = node.owner
    plan = owner.prepared
    AG._enqueue_pyramid_rate_field!(owner.field_input, plan, owner.amplitude_scale)
    native = W._pyramid_native_rate!(plan.front_end, plan.input,
        Backends.launch_kernel_async!, node.transform)
    W._enqueue_prepared_pyramid_lgs!(plan.plan.lgs_model)
    factor = W.pyramid_output_sampling_factor(plan.front_end, plan.input.metadata.dimensions[1])
    out = plan.output.values
    Backends.launch_kernel_async!(Backends.execution_style(out), W.bin2d_kernel!,
        out, native, factor, size(out, 1), size(out, 2); ndrange=size(out))
    return nothing
end

AG.reset_graph_node!(node::CallbackRate) = AG.reset_graph_node!(node.owner)

function pyramid_owner(graph)
    return only(node.owner for node in values(graph.nodes) if node.owner isa AG._PyramidRateOwner)
end

function recapture(graph)
    owner = pyramid_owner(graph)
    workspace = owner.prepared.workspace
    batch = workspace.modulation_batch
    ws = batch.fft_workspace
    return Backends._with_prepared_device_execution_context(graph.context) do
        mask = permutedims(workspace.pyramid_mask)
        inverse = masked_inverse(ws.field_stack, mask)
        _, transform = padding_variants((; ws), inverse)
        candidate = CallbackRate(owner, transform)
        owners = map(values(graph.nodes)) do node
            node.owner === owner ? candidate : node.owner
        end
        GC.gc(true)
        captured = AG.GraphCore._capture_frame(owners, graph.delayed_links,
            graph.state.delayed_values, graph.context)
        execution = AG.GraphCore._PreparedCapturedGraphExecution(captured, length(owners))
        replay = AG.PreparedAlgorithmGraph(graph.name, graph.target, graph.context,
            graph.nodes, execution, graph.delayed_links, graph.inputs, graph.outputs,
            graph.state)
        # The HIP executable borrows the descriptors and transposed mask.
        return (; replay, transform)
    end
end

function inventory(graph)
    logical = AG.captured_graph_node_count(graph)
    @assert logical == length(graph.nodes) > 0
    hip = graph.execution.captured.graph
    count = Ref{Csize_t}(0)
    HIP.hipGraphGetNodes(hip, C_NULL, count)
    nodes = Vector{HIP.hipGraphNode_t}(undef, count[])
    HIP.hipGraphGetNodes(hip, nodes, count)
    kind = Ref{HIP.hipGraphNodeType}()
    kernels = 0
    for node in nodes
        HIP.hipGraphNodeGetType(node, kind)
        kernels += kind[] == HIP.hipGraphNodeTypeKernel
    end
    return (; logical, kernels, other=length(nodes) - kernels)
end
