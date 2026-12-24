# Recapture benchmark controls with either the tiled or complex FFT path.
import AdaptiveOpticsSim, AMDGPU
using AdaptiveOpticsSim: Backends, Optics, WavefrontSensors
using AdaptiveOpticsSim.AlgorithmGraphs
using AMDGPU: HIP
using FFTW, LinearAlgebra, Statistics
include("../reference.jl")

const AG = AlgorithmGraphs
const W = WavefrontSensors
const AMD = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)

struct TiledRate{O}
    owner::O
end

struct ComplexRate{O}
    owner::O
end

function W._pyramid_intensity_input!(ws::AMD.ROCPyramidFFT,
        batch, mask, style, launch, ::ComplexRate)
    W._pyramid_fft_mask_bfft!(ws, batch, mask, style, launch, Backends.enqueue_fft_plan!)
    return batch.field_stack
end

function W._pyramid_intensity_input!(ws::AMD.ROCPyramidFFT,
        batch, mask, style, launch, ::TiledRate)
    return W._pyramid_intensity_input!(ws.tiled, batch, mask, style, launch,
        Backends.enqueue_fft_plan!)
end

# The package's enqueuer fixes the FFT function. Supply the benchmark
# transform to the same native-rate calculation and preserve output sampling.
AG.enqueue_captured_graph_node!(node::Union{TiledRate,ComplexRate}) =
    enqueue_rate!(node.owner, Backends.launch_kernel_async!, node)

function enqueue_rate!(owner, launch, execute!)
    plan = owner.prepared
    AG._enqueue_pyramid_rate_field!(owner.field_input, plan, owner.amplitude_scale)
    native = W._pyramid_native_rate!(plan.front_end, plan.input, launch, execute!)
    W._enqueue_prepared_pyramid_lgs!(plan.plan.lgs_model)
    factor = W.pyramid_output_sampling_factor(plan.front_end, plan.input.metadata.dimensions[1])
    out = plan.output.values
    Backends.launch_kernel_async!(Backends.execution_style(out), W.bin2d_kernel!,
        out, native, factor, size(out, 1), size(out, 2); ndrange=size(out))
    return nothing
end

AG.reset_graph_node!(node::Union{TiledRate,ComplexRate}) = AG.reset_graph_node!(node.owner)

function pyramid_owner(graph)
    return only(node.owner for node in values(graph.nodes) if node.owner isa AG._PyramidRateOwner)
end

function recapture(graph, adapter=TiledRate)
    owner = pyramid_owner(graph)
    return Backends._with_prepared_device_execution_context(graph.context) do
        replacement = adapter(owner)
        owners = map(values(graph.nodes)) do node
            node.owner === owner ? replacement : node.owner
        end
        GC.gc(true)
        captured = AG.GraphCore._capture_frame(owners, graph.delayed_links,
            graph.state.delayed_values, graph.context)
        execution = AG.GraphCore._PreparedCapturedGraphExecution(captured, length(owners))
        return AG.PreparedAlgorithmGraph(graph.name, graph.target, graph.context,
            graph.nodes, execution, graph.delayed_links, graph.inputs, graph.outputs,
            graph.state, graph.connections, nothing)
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
