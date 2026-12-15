include("graph.jl")

const Ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

# Only the same immutable prescription and device qualify. Each owner gets
# fresh execution state. Output bindings are supplied by the caller.
function compare_owner(iteration, node, reference, reuse)
    original = Ext._scalar_train(node.owner)
    geometry = reuse ? (masks=original.workspace.masks, surfaces=original.surfaces) : nothing
    outputs = (; output=similar(original.output))
    label = reuse ? "reuse_geometry" : "new_geometry"
    owner = measure(iteration, label, Ext._prepare_train_owner, original.plan,
        node.inputs, outputs, target, geometry)
    train = Ext._scalar_train(owner)
    @assert train.output !== original.output
    @assert train.workspace.wavefront.field !== original.workspace.wavefront.field
    @assert Proper.fft_workspace(train.workspace.context).scratch !==
        Proper.fft_workspace(original.workspace.context).scratch
    if reuse
        @assert train.surfaces === original.surfaces
        @assert train.workspace.masks === original.workspace.masks
    end
    fill!(train.output, NaN32)
    AlgorithmGraphs.step_graph_node!(owner)
    AMDGPU.synchronize()
    @assert Array(train.output) == reference.image
    @assert Array(train.workspace.wavefront.field) == reference.field
    return nothing
end

function compare_train(path, name, key)
    model = measure(1, "declaration", declaration_for, path, name)
    system = measure(1, "system", build_system, model)
    graph = system.graph
    check_graph(graph)
    step_graph!(graph)
    node = getproperty(graph.nodes, key)
    train = Ext._scalar_train(node.owner)
    reference = (image=Array(train.output), field=Array(train.workspace.wavefront.field))
    @assert 0 < sum(Float64, reference.image) < Inf
    for iteration in 1:7
        for reuse in (iseven(iteration), isodd(iteration))
            GC.gc(true)
            compare_owner(iteration, node, reference, reuse)
        end
    end
    reset_graph!(graph)
    step_graph!(graph)
    @assert Array(train.output) == reference.image
    @assert Array(train.workspace.wavefront.field) == reference.field
    println("verified,", key, ",", sum(Float64, reference.image))
end

compare_train(ARGS[1], ARGS[2], Symbol(ARGS[3]))
@assert !any(pkg -> pkg.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
