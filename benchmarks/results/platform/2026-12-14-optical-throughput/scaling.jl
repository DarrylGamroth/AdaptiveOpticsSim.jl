# Offline diagnostic for the fitted cameras on a 68-SM GA102.
# Re-record a single chain on a green stream. Launching an existing graph
# on that stream would still use the resources assigned at capture time.
include("../../../cuda/instruments/fidelity.jl")
const NVTX = CUDA.CUDATools.Profile.NVTX
const LEVELS = (68, 64, 60, 52, 36, 16)

function with_partition(f, n, paired)
    sm = C.CU_DEV_RESOURCE_TYPE_SM
    all = Ref{C.CUdevResource}()
    C.cuDeviceGetDevResource(CUDA.device(), all, sm)
    @assert all[].sm.smCount == 68  # This experiment uses the RTX 3080 split below.
    group = Ref{C.CUdevResource}()
    groups = Ref{Cuint}(1)
    leftover = Ref{C.CUdevResource}()
    C.cuDevSmResourceSplitByCount(group, groups, all, leftover, 0, n)
    @assert groups[] == 1 && group[].sm.smCount == n
    if paired
        @assert leftover[].sm.smCount == 68 - n
        return with_group(group) do stream
            with_group(leftover) do other
                f(stream, other)
            end
        end
    end
    return with_group(stream -> f(stream, nothing), group)
end

function with_group(f, group)
    n = group[].sm.smCount
    sm = C.CU_DEV_RESOURCE_TYPE_SM
    desc = Ref{C.CUdevResourceDesc}()
    C.cuDevResourceGenerateDesc(desc, group, 1)
    ctx = Ref{C.CUgreenCtx}()
    C.cuGreenCtxCreate(ctx, desc[], CUDA.device(), C.CU_GREEN_CTX_DEFAULT_STREAM)
    try
        stream = Ref{C.CUstream}()
        C.cuGreenCtxStreamCreate(stream, ctx[], C.CU_STREAM_NON_BLOCKING, 0)
        try
            selected = Ref{C.CUdevResource}()
            C.cuStreamGetDevResource(stream[], selected, sm)
            @assert selected[].sm.smCount == n
            return f(stream[])
        finally
            C.cuStreamDestroy_v2(stream[])
        end
    finally
        C.cuGreenCtxDestroy(ctx[])
    end
end

function submit_node(node, stream)
    kind = C.nodetype(node)
    if kind == C.CU_GRAPH_NODE_TYPE_KERNEL
        params = Ref{C.CUDA_KERNEL_NODE_PARAMS}()
        C.cuGraphKernelNodeGetParams_v2(node, params)
        p = params[]
        @assert p.func != C_NULL
        C.cuLaunchKernel(p.func, p.gridDimX, p.gridDimY, p.gridDimZ,
            p.blockDimX, p.blockDimY, p.blockDimZ, p.sharedMemBytes,
            stream, p.kernelParams, p.extra)
    elseif kind == C.CU_GRAPH_NODE_TYPE_MEMSET
        params = Ref{C.CUDA_MEMSET_NODE_PARAMS}()
        C.cuGraphMemsetNodeGetParams(node, params)
        p = params[]
        @assert p.height == 1 && p.elementSize in (1, 2, 4)
        if p.elementSize == 1
            C.cuMemsetD8Async(p.dst, p.value % UInt8, p.width, stream)
        elseif p.elementSize == 2
            C.cuMemsetD16Async(p.dst, p.value % UInt16, p.width, stream)
        else
            C.cuMemsetD32Async(p.dst, p.value, p.width, stream)
        end
    else
        error("Unexpected node $kind")
    end
end

# Only extract a single dependency chain. Preserve every node and its arguments.
function ordered_nodes(source)
    nodes = C.nodes(source)
    n = Ref{Csize_t}(0)
    C.cuGraphGetEdges_v2(source, C_NULL, C_NULL, C_NULL, n)
    a = Vector{C.CUgraphNode}(undef, n[])
    b = similar(a)
    if !isempty(a)
        C.cuGraphGetEdges_v2(source, a, b, C_NULL, n)
    end
    @assert length(a) == length(nodes) - 1
    lookup = Dict(node.handle => node for node in nodes)
    next = Dict(zip(a, b))
    @assert length(next) == length(a)
    h = only(setdiff(keys(lookup), b))
    ordered = C.CuGraphNode[lookup[h]]
    while haskey(next, h)
        h = next[h]
        push!(ordered, lookup[h])
    end
    @assert length(ordered) == length(nodes)
    return ordered
end

function capture_nodes(nodes, stream)
    graph = Ref{C.CUgraph}()
    C.cuStreamBeginCapture_v2(stream, C.CU_STREAM_CAPTURE_MODE_THREAD_LOCAL)
    try
        for node in nodes
            submit_node(node, stream)
        end
    finally
        C.cuStreamEndCapture(stream, graph)
    end
    try
        exe = Ref{C.CUgraphExec}()
        C.cuGraphInstantiateWithFlags(exe, graph[], 0)
        return exe[]
    finally
        C.cuGraphDestroy(graph[])
    end
end

function streaming!(out, x)
    i = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x
    @inbounds out[i] = x[i]
    return
end

function arithmetic!(out, x)
    i = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x
    a = @inbounds x[i]
    b, c, d = a + 1f0, a + 2f0, a + 3f0
    for _ in Int32(1):Int32(256)
        a = fma(a, 0.99999f0, 0.001f0)
        b = fma(b, 0.99996f0, 0.004f0)
        c = fma(c, 0.99998f0, 0.002f0)
        d = fma(d, 0.99997f0, 0.003f0)
    end
    @inbounds out[i] = a + b + c + d
    return
end

function control(f, name, n)
    x = CUDA.fill(0.125f0, n)
    out = similar(x)
    function launch()
        @cuda threads=256 blocks=div(n, 256) f(out, x)
        return nothing
    end
    launch()
    CUDA.synchronize()
    reference = Array(out)
    captured = CUDA.capture(launch)
    return (; name, nodes=ordered_nodes(captured), reference, out, owner=x, reps=64)
end

function camera(definition, probe, target, name)
    owner = IC.prepare_system(definition; simulation_graph=name, target,
        execution=CapturedGraphExecution()).graph
    reference = Float32.(response!(owner, probe))
    nodes = ordered_nodes(owner.execution.captured.graph)
    out = graph_output(owner, :intensity)
    return (; name, nodes, reference, out, owner, reps=8)
end

function replay!(exe, stream, n)
    for _ in 1:n
        C.cuGraphLaunch(exe, stream)
    end
    C.cuStreamSynchronize(stream)
    return nothing
end

function measure!(job, exe, stream, events, level, trace)
    if trace
        label = string(job.name, "_", level)
        NVTX.@range label replay!(exe, stream, 8)
    else
        start, stop = events
        C.cuEventRecord(start, stream)
        for _ in 1:job.reps
            C.cuGraphLaunch(exe, stream)
        end
        C.cuEventRecord(stop, stream)
        C.cuStreamSynchronize(stream)
        us = CUDA.elapsed(start, stop) * 1e6 / job.reps
        println("event ", job.name, " ", level, " ", us)
    end
end

function trial!(jobs, count, trace, load=nothing)
    with_partition(count, load !== nothing) do stream, other
        events = (CUDA.CuEvent(), CUDA.CuEvent())
        level = isnothing(load) ? string(count) : string(count, "_", load.name)
        pressure = isnothing(load) ? nothing : capture_nodes(load.nodes, other)
        try
            for job in jobs
                exe = capture_nodes(job.nodes, stream)
                try
                    fill!(job.out, Float32(NaN))
                    CUDA.synchronize()
                    replay!(exe, stream, 1)
                    @assert Array(job.out) == job.reference job.name
                    if pressure !== nothing
                        # Queue enough work to cover the measured region.
                        # The analysis checks actual overlap and disjoint SMs.
                        for _ in 1:210
                            C.cuGraphLaunch(pressure, other)
                        end
                    end
                    measure!(job, exe, stream, events, level, trace)
                    isnothing(other) || C.cuStreamSynchronize(other)
                    @assert Array(job.out) == job.reference job.name
                finally
                    C.cuGraphExecDestroy(exe)
                end
            end
        finally
            isnothing(pressure) || C.cuGraphExecDestroy(pressure)
        end
    end
    flush(stdout)
end

function sweep!(jobs, loads, trace, blocks)
    for k in 1:blocks
        for j in eachindex(LEVELS)
            trial!(jobs, LEVELS[mod1(k + j - 1, length(LEVELS))], trace)
        end
        for i in eachindex(loads)
            trial!(jobs, 52, trace, loads[mod1(k + i - 1, length(loads))])
        end
    end
end

function scaling(root, counters)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    definition = joinpath(root, "generated", "fitted-no-ghosts", "definition.yaml")
    probe = camera_probes(root)[2]
    target = B.compute_device(CUDA.zeros(Float32, 1))
    cameras = map(("llowfs", "scc", "scc_unfringed")) do name
        camera(definition, probe, target, name)
    end
    if counters
        # For Nsight Compute use the original, unrestricted native captures.
        CUDA.@profile external=true begin
            for job in cameras
                step_graph!(job.owner)
            end
            CUDA.synchronize()
        end
        @assert all(job -> Array(job.out) == job.reference, cameras)
        return
    end
    jobs = (control(streaming!, "copy", 2^24), control(arithmetic!, "fma", 2^20), cameras...)
    loads = (control(streaming!, "memory", 2^24), control(arithmetic!, "compute", 2^20))
    # The raw driver nodes refer to the original storage, plans and workspace.
    GC.@preserve jobs loads begin
        trial!(jobs, 68, false)
        println("start times ", time())
        sweep!(jobs, loads, false, 6)
        println("start trace ", time())
        CUDA.@profile external=true sweep!(jobs, loads, true, 3)
    end
    println("Verified output equality at all SM counts ", time())
end

scaling(joinpath(abspath(first(ARGS)), "spiders"), last(ARGS) == "counters")
