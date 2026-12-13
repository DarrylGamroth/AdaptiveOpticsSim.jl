_condition_bits(lane, ::Tuple{}) = UInt32(0)

function _condition_bits(lane, flags::Tuple)
    array, shift = first(flags)
    bits = UInt32(0)
    for i in lane:32:length(array)
        bits |= UInt32(@inbounds array[i])
    end
    return (bits << shift) | _condition_bits(lane, Base.tail(flags))
end

# One warp reduces block flags from all checks in a stage. A single lane
# controls the branch and publishes the same decision for host bookkeeping.
function _set_graph_condition!(handle, status, stage, flags)
    lane = threadIdx().x
    bits = _condition_bits(lane, flags)
    for offset in (16, 8, 4, 2, 1)
        bits |= CUDA.shfl_down_sync(typemax(UInt32), bits, offset)
    end
    if lane == 1
        @inbounds status[stage] = UInt8(bits)
        ccall("extern cudaGraphSetConditional", llvmcall, Cvoid, (UInt64, UInt32),
            handle, UInt32(iszero(bits)))
    end
    return nothing
end

# The driver clones each child, preserving its internal dependencies. The
# next child waits for the entire preceding graph, including all its leaves.
function _append_child_graphs!(parent, children, dependencies=CUDA.CUDACore.CUgraphNode[])
    driver = CUDA.CUDACore
    for child in children
        node = Ref{driver.CUgraphNode}()
        driver.cuGraphAddChildGraphNode(node, parent, dependencies, length(dependencies),
            child.graph)
        dependencies = [node[]]
    end
    return dependencies
end

function _append_conditional!(graph, handle, frontier, pass, fail)
    driver = CUDA.CUDACore
    count = isempty(fail) ? 1 : 2
    # CUgraphNodeParams is a tagged union. Zero the reserved fields and use
    # the binding's typed field accessors for the conditional payload.
    params = Ref(driver.CUgraphNodeParams(ntuple(_ -> UInt8(0), sizeof(driver.CUgraphNodeParams))))
    GC.@preserve params begin
        ptr = Base.unsafe_convert(Ptr{driver.CUgraphNodeParams}, params)
        ptr.type = driver.CU_GRAPH_NODE_TYPE_CONDITIONAL
        ptr.conditional = driver.CUDA_CONDITIONAL_NODE_PARAMS(handle,
            driver.CU_GRAPH_COND_TYPE_IF, count, C_NULL,
            Base.unsafe_convert(driver.CUcontext, graph.ctx))
    end
    node = Ref{driver.CUgraphNode}()
    deps = [n.handle for n in frontier]
    driver.cuGraphAddNode_v2(node, graph, deps, C_NULL, length(deps), params)
    # The driver owns these body graphs for the lifetime of the conditional.
    bodies = params[].conditional.phGraph_out
    _append_child_graphs!(unsafe_load(bodies, 1), pass)
    isempty(fail) || _append_child_graphs!(unsafe_load(bodies, 2), fail)
    return [node[]]
end

# IF/ELSE needs driver support for 12.8. The device setter first appeared
# in the 12.3 compiler, which CUDA.jl can select independently of the driver.
Backends._supports_conditional_graphs(::CUDAPreparedDeviceExecutionContext) =
    CUDA.driver_version() >= v"12.8" && CUDA.compiler_version() >= v"12.3"

function Backends._capture_conditional_graph(context::CUDAPreparedDeviceExecutionContext,
        status, stages)
    driver = CUDA.CUDACore
    graph = driver.CuGraph()
    dependencies = driver.CUgraphNode[]
    for (index, stage) in enumerate(stages)
        handle = Ref{driver.CUgraphConditionalHandle}()
        driver.cuGraphConditionalHandleCreate(handle, graph, context.context, 0, 0)
        dependencies = _append_child_graphs!(graph, stage.checks, dependencies)
        # The first stage has no predecessors for a pupil-only train.
        after = driver.CuGraphNode[driver.CuGraphNode(node, graph) for node in dependencies]
        kernel = CUDA.@cuda launch=false _set_graph_condition!(
            handle[], status, index, stage.flags)
        frontier = driver.capture!(graph; after, stream=context.stream) do
            # Child nodes added via the driver bypass CUDA.jl capture. Lease
            # their memory on the parent so CUDA.launch orders access even
            # when the caller last wrote an input on another stream.
            capture = driver.current_capture(context.stream)
            for children in (stage.checks, stage.pass, stage.fail), child in children
                for memory in child.graph.memory
                    driver.record!(capture, memory)
                end
            end
            kernel(handle[], status, index, stage.flags; threads=32)
        end
        dependencies = _append_conditional!(graph, handle[], frontier, stage.pass, stage.fail)
    end
    return CUDAPreparedDeviceGraph(graph, CUDA.instantiate(graph), nothing)
end
