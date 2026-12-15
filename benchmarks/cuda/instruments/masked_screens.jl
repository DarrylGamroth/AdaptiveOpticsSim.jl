# julia --project=benchmarks/cuda/instruments masked_screens.jl cuda SIMULATIONS
include("optical_exposures.jl")

# Keep the same optical prescription, FFT plans, live bindings and products.
# Rebuild only the screen maps and prefix schedules for the two controls.
struct ScreenControl{O,M}
    owner::O
    merge::M
end

Ext._compiled_paths_node_product!(owner, product, control::ScreenControl) =
    Ext._compiled_paths_node_product!(control.owner, product, control.merge)

function screen_control(owner, merge, support)
    plan, w = owner.plan, owner.workspace
    operations = Ext._compiled_paths_operations(plan, w.field, support)
    entrances = Ext._compiled_paths_entrance_maps(plan.paths, operations)
    fields = map(fieldnames(typeof(w))) do key
        key === :operations && return operations
        key === :entrance_maps && return entrances
        return getfield(w, key)
    end
    workspace = Ext.CompiledPathsWorkspace(fields...)
    execution = Ext._compiled_paths_prepare_execution(plan, workspace)
    candidate = Ext.PreparedCompiledPaths(plan, workspace,
        owner.inputs, owner.products, owner.execution_context, owner.synthesis, execution)
    # These fitted prefixes have no cross-anchor checkpoint dependencies.
    @assert all(s -> s.prefix.count == 0 && isempty(s.prefix.checkpoints), plan.shared_prefixes)
    prefixes = Ext._compiled_paths_seal([(execution.shared[3i - 2], true)
        for i in eachindex(plan.paths)])
    schedule = Ext.SCCFieldMerge(execution.steps, prefixes, merge.resampling,
        merge.image_resample, merge.defocus, merge.composed)
    return ScreenControl(candidate, schedule)
end

function screen_storage(w)
    # Count each allocation once. Exclude the original prescription.
    buffers = Base.IdSet()
    for op in w.operations
        push!(buffers, op.temporary)
        for a in (op.dense.input, op.dense.temporary, op.dense.mapped, op.dense.opd)
            push!(buffers, a)
        end
        s = op.screen
        isnothing(s) && continue
        local_map = s.interpolation
        for a in (local_map.input, local_map.temporary, local_map.mapped, local_map.opd,
                s.attenuation, s.rows, s.columns)
            push!(buffers, a)
        end
    end
    for (_, _, phase, attenuation) in w.entrance_maps.maps
        push!(buffers, phase, attenuation)
    end
    return sum(sizeof, buffers)
end

separate_screens(owner, merge) = screen_control(owner, merge, _ -> nothing)
dense_screens(owner, merge) = screen_control(owner, merge, axes)

function screen_variants(owner, merge)
    w = owner.workspace
    screens = [op.screen for op in w.operations if !isnothing(op.screen)]
    @test length(screens) == 6
    @test all(s -> size(s.interpolation.opd) == (67, 67), screens)
    @test length(w.entrance_maps.maps) == 1
    separate = separate_screens(owner, merge)
    dense = dense_screens(owner, merge)
    println("screen bytes ", screen_storage(separate.owner.workspace), " ", screen_storage(w))
    return (; bounded=merge, dense, separate)
end

function ordinary_response!(graph, probe)
    prepared = response!(graph, probe)
    node = AG.prepared_graph_node(graph, :scc)
    products = Ext._enqueue_compiled_paths!(node.propagation, false, false, false)
    reference = first(node.selection) == Val(:fringed) ? products.fringed : products.unfringed
    @test relative_error(prepared, reference) < 1e-4
    return Float64.(reference)
end

function screen_cameras(root)
    definition = joinpath(root, "generated", "fitted-no-ghosts", "definition.yaml")
    probes = camera_probes(root)
    @testset "Masked screen cameras" begin
        fringed, unfringed = map(("scc", "scc_unfringed")) do branch
            compare_optics(definition, branch, probes, screen_variants;
                reference! = ordinary_response!)
        end
        selected = fitted_region(root, "fitted-no-ghosts")
        for (a, b) in zip(fringed, unfringed)
            reference = (a.reference - b.reference)[selected]
            for key in keys(a.variants)
                difference = (a.variants[key] - b.variants[key])[selected]
                error = relative_error(difference, reference)
                println("fringe ", key, " ", error)
                @test error < 1e-3
            end
        end
    end
end

function screen_exposures(root; measure! = Clocked.benchmark!)
    target = B.compute_device(CUDA.zeros(Float32, 1))
    base = Clocked.clocked_plant(root, target, 5, :midpoint)
    branches = Clocked.branch_graphs(base.science.plant)
    commands = Clocked.probe_commands(base.science)
    expected = Clocked.check_pair!(base, commands)
    cpu = Clocked.clocked_plant(root, Clocked.CPU, 5, :midpoint)
    reference = Clocked.check_pair!(cpu, commands)
    Clocked.check_replay!(base, commands, reference)
    owners = map((dense_screens, separate_screens)) do control
        compare(owner, merge) = (control(owner, merge),)
        (; f=recapture(branches.fringed, Val(:scc), compare),
            u=recapture(branches.unfringed, Val(:scc), compare))
    end
    GC.@preserve owners begin
        variants = map(owners) do pair
            replacement = (; fringed=pair.f.prepared, unfringed=pair.u.prepared)
            checked_substitution(base, merge(branches, replacement), commands, expected)
        end
        measure!((base, variants...), commands[2];
            labels=("bounded", "dense", "separate"))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    root = joinpath(abspath(Clocked.SIMULATIONS), "spiders")
    screen_cameras(root)
    @testset "Masked screen exposures" begin
        screen_exposures(root)
    end
end
