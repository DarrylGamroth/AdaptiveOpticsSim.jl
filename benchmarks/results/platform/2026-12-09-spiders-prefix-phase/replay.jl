# Run with the CPU or GPU project and the instrument compiler on JULIA_LOAD_PATH.
# Pass the backend, simulation checkout, and optionally `timing FRAMES`.
include(joinpath(@__DIR__, "../../../../test/spiders_external_pupil.jl"))

const ProperExt = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
const FIELD_RTOL = 1e-4
const FIELD_FLUX_RTOL = 2e-5
const OPTICAL_NODE_NAMES = (:llowfs, :scc, :scc)
const sampled_fields = Vector{NamedTuple}()
const preceding_prefix = Ref{Matrix{ComplexF32}}()

function ordinary_prefix!(path, count)
    train = path.train
    workspace = train.workspace
    ProperExt._begin_sampled_pupil!(train, path.entrance)
    for index in 1:count
        ProperExt._step_opd_optic!(workspace, path.inputs[index], train.plan.steps[index],
            workspace.masks[index], path.interpolation[index])
    end
    return workspace.wavefront.field
end

function copied_field(graph, path)
    return AG._with_prepared_device_execution_context(graph.context) do
        Array(path.train.workspace.wavefront.field)
    end
end

function complex_error(actual, expected)
    difference = sum(eachindex(actual, expected)) do index
        abs2(ComplexF64(actual[index]) - ComplexF64(expected[index]))
    end
    return sqrt(difference / field_energy(expected))
end

field_energy(field) = sum(z -> abs2(ComplexF64(z)), field)

function field_comparison(actual, expected)
    @assert size(actual) == size(expected) && all(isfinite, actual)
    field_error = complex_error(actual, expected)
    reference = field_energy(expected)
    @assert reference > 0
    flux_error = abs(field_energy(actual) - reference) / reference
    @assert field_error <= FIELD_RTOL && flux_error <= FIELD_FLUX_RTOL (field_error, flux_error)
    return (; field_error, flux_error, reference)
end

function save_field(sequence, product, field)
    run_path = get(ENV, "AOS_RUN_DIRECTORY", "")
    isempty(run_path) && return
    get(ENV, "AOS_SAVE_FIELDS", "1") == "1" || return
    path = joinpath(run_path, "field-$sequence-$product.bin")
    open(io -> write(io, field), path, "w")
    return nothing
end

function record_fields!(sequence, shared, active, coordinated, graphs, reference)
    owner = AG.prepared_graph_node(coordinated, :propagation)
    prefix = owner.prefix
    if sequence == 1 && isdefined(ProperExt, :PreparedWaistStep)
        selected = findall(step -> step isa ProperExt.PreparedWaistStep, owner.prefix_steps)
        if Accelerator === nothing
            @assert isempty(selected) && owner.prefix_steps === prefix.train.plan.steps
        else
            @assert selected == [4] selected
            @assert prefix.train.plan.steps[4].name == "bay4_focus"
        end
    end
    actual = copied_field(coordinated, prefix)
    if shared
        # Use an independently authored CPU train with the same staged pupil
        # and runtime DM. Execute the ordinary solver up to the actual fork.
        cpu_train = AG.prepared_graph_node(reference[active], OPTICAL_NODE_NAMES[active])
        expected = ordinary_prefix!(cpu_train, length(prefix.train.plan.steps))
        stats = field_comparison(actual, expected)
        sensitivity = if isassigned(preceding_prefix)
            complex_error(preceding_prefix[], expected)
        else
            complex_error(im .* expected, expected)
        end
        @assert sensitivity > 10 * max(stats.field_error, eps(Float32)) sensitivity
        push!(sampled_fields, (; sequence, shared, plane="prefix", path="shared", sensitivity, stats...))
        save_field(sequence, "prefix", actual)
        preceding_prefix[] = actual
    else
        @assert actual == preceding_prefix[]
        for index in (1, active)
            node = OPTICAL_NODE_NAMES[index]
            actual_path = AG.prepared_graph_node(graphs[index], node)
            cpu_path = AG.prepared_graph_node(reference[index], node)
            actual_branch = copied_field(graphs[index], actual_path)
            expected = cpu_path.train.workspace.wavefront.field
            stats = field_comparison(actual_branch, expected)
            push!(sampled_fields, (; sequence, shared, plane="branch_output", path=string(node), stats...))
            save_field(sequence, string(node), actual_branch)
        end
    end
    return nothing
end

function allocation_samples!(submit::F, counts, plant, coordinated, first_sequence, frames) where {F}
    rows = Vector{NamedTuple{(:sequence, :host_bytes, :host_allocations, :device_bytes, :device_allocations),
        NTuple{5,Int}}}(undef, frames)
    for (index, sequence) in enumerate(first_sequence:first_sequence + frames - 1)
        device_bytes_before, device_allocations_before = AllocStats.alloc_bytes, AllocStats.alloc_count
        before = Base.gc_num()
        submit(sequence)
        after = Base.gc_num()
        device_bytes_after, device_allocations_after = AllocStats.alloc_bytes, AllocStats.alloc_count
        diff = Base.GC_Diff(after, before)
        rows[index] = (; sequence, host_bytes=diff.allocd,
            host_allocations=Base.gc_alloc_count(diff),
            device_bytes=Int(device_bytes_after - device_bytes_before),
            device_allocations=Int(device_allocations_after - device_allocations_before))
        check_matched_step(plant, coordinated, sequence)
    end
    check_matched_frames!(counts, frames)
    return rows
end

toml_row(row) = Dict(string(key) => value for (key, value) in pairs(row))

function measure_replay!(plant, pupil, amplitude, period, coordinated)
    @assert length(sampled_fields) == 5
    fields = toml_row.(sampled_fields)
    frames = TIMING ? parse(Int, ARGS[4]) : parse(Int, get(ENV, "AOS_TIMING_FRAMES", "0"))
    frames == 0 && return (; field_comparisons=fields)
    @assert Accelerator !== nothing && iseven(frames) && frames > 0
    preceding_prefix[] = Matrix{ComplexF32}(undef, 0, 0)
    GC.gc()
    submit, counts = matched_submission(plant, pupil, amplitude, period)
    warmup_frames = 2WARMUP_FRAMES
    time_matched_frames!(submit, counts, plant, coordinated, 5, warmup_frames)
    elapsed_ns = time_matched_frames!(submit, counts, plant, coordinated, 5 + warmup_frames, frames)
    allocation_start = 5 + warmup_frames + frames
    allocation_samples!(submit, counts, plant, coordinated, allocation_start, 8)
    rows = allocation_samples!(submit, counts, plant, coordinated, allocation_start + 8, 32)
    return (; warmup_frames, elapsed_ns, field_comparisons=fields, allocations=toml_row.(rows))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(BACKEND, SIMULATIONS, measure_replay!; observe_fields! = record_fields!)
end
