# Benchmark-only change to spectral envelope packing in a frozen fitted SCC replay.
using AdaptiveOpticsSim, Proper, FITSIO, YAML, SHA, LinearAlgebra, Statistics, Test
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Optics: @kernel, @index

const AOG = AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const O = AdaptiveOpticsSim.Optics
const KA = O.KernelAbstractions
const PRODUCTS = (:unfringed, :fringed, :reference)
const BACKEND = first(ARGS)
if BACKEND == "cuda"
    import CUDA
    @assert CUDA.functional()
    CUDA.allowscalar(false)
    const DeviceArray = CUDA.CuArray
    const device_binding = CUDA.cudaconvert
    const synchronize_uploads = CUDA.synchronize
    const target = B.AcceleratorComputeDevice(B.CUDABackend(), 0)
elseif BACKEND == "amdgpu"
    import AMDGPU
    @assert AMDGPU.functional()
    AMDGPU.allowscalar(false)
    const DeviceArray = AMDGPU.ROCArray
    const device_binding = AMDGPU.rocconvert
    const synchronize_uploads = AMDGPU.synchronize
    const target = B.AcceleratorComputeDevice(B.AMDGPUBackend(), 1)
else
    error("select cuda or amdgpu")
end
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)

@kernel function pack_envelopes!(packed, bindings, rows)
    row, column, envelope = @index(Global, NTuple)
    @inbounds packed[row + (column - 1) * rows, envelope] = bindings[envelope][row, column]
end

# The override is more specific than the production entry and delegates to it
# with an empty table. During candidate native capture it substitutes only the
# pack loop. The dict is never consulted by either captured graph on replay.
const TABLES = IdDict{O.PreparedSpectralSynthesis,AbstractVector}()
const USED = Base.IdSet{O.PreparedSpectralSynthesis}()
function O._synthesize_spectrum!(style::B.AcceleratorStyle, synthesis::O.PreparedSpectralSynthesis)
    bindings = get(TABLES, synthesis, nothing)
    if bindings === nothing
        return invoke(O._synthesize_spectrum!, Tuple{B.AcceleratorStyle,Any}, style, synthesis)
    end
    push!(USED, synthesis)
    return synthesize_with_table!(style, synthesis, bindings)
end

function synthesize_with_table!(style, synthesis, bindings)
    plan = synthesis.plan
    calibration = plan.resident_calibration
    packed = synthesis.workspace.packed_envelopes
    fields = synthesis.workspace.packed_channel_fields
    B.launch_kernel_async!(style, pack_envelopes!, packed, bindings, plan.shape[1];
        ndrange=(plan.shape..., length(bindings)))
    mode = plan.summation
    B.launch_kernel_async!(style, O._spectral_synthesis_fields_kernel!, fields,
        packed, calibration.basis, calibration.coefficients, calibration.weights,
        plan.n_anchor, mode === :coherent_modes; ndrange=size(fields))
    coherence = mode === :coherent_modes ? calibration.mode_factors : calibration.visibility
    O._spectral_synthesis_accumulate!(style, synthesis, fields, coherence, calibration, Val(mode))
    return synthesis.products.output
end

file_hash(path) = bytes2hex(open(sha256, path))

function fitted_inputs(application, name)
    graph_path = joinpath(application, "optics/generated/fitted/$name.yaml")
    document = YAML.load_file(graph_path)
    entry = only(document["nodes"])
    config = entry["config"]
    @test entry["type"] == "compiled_optical_paths_f32"
    @test config["summation"] == "coherent_modes"
    config["model_path"] = joinpath(application, config["model_path"])
    model_identity = file_hash(config["model_path"])
    @test model_identity == config["model_sha256"]
    descriptions = YAML.load_file(joinpath(application, "optics/generated/bindings.yaml"))
    descriptor = descriptions[entry["bindings"]["entrance_reference_amplitude"]]
    reference_path = joinpath(application, descriptor["path"])
    reference_identity = file_hash(reference_path)
    @test reference_identity == descriptor["sha256"]
    reference = FITS(reference_path, "r") do file
        permutedims(read(file[descriptor["hdu"]]), Tuple(descriptor["axes"]))
    end
    @test eltype(reference) === Float32
    @test size(reference) == Tuple(descriptor["shape"]) == Tuple(config["pupil_grid"]["size"])
    dm_shape = Tuple(config["dm_grid"]["size"])
    frame_bindings = map(DeviceArray, (dm_opd=zeros(Float32, dm_shape),
        pupil_opd=zeros(Float32, size(reference)), pupil_amplitude=reference))
    definition = load_algorithm_graph(document; bindings=frame_bindings)
    identity = (graph=file_hash(graph_path), model=model_identity, reference=reference_identity)
    return (; definition, reference, dm_shape, identity)
end

function capture_with_tables(baseline, tables)
    owner = AOG.prepared_graph_node(baseline, :scc)
    for (synthesis, table) in zip(owner.propagation.synthesis, tables)
        table === nothing || (TABLES[synthesis] = table)
    end
    empty!(USED)
    (; name, target, context, nodes, delayed_links, inputs, outputs) = baseline
    state = AOG.GraphCore.AlgorithmGraphState((), UInt64(0), UInt64(0), false, false)
    @assert isempty(delayed_links) && length(nodes) == 1
    preparation = AOG.GraphCore._GraphExecutionPreparation((context,), (context,))
    try
        execution = B._with_prepared_device_execution_context(context) do
            AOG.GraphCore._prepare_graph_execution(CapturedGraphExecution(), values(nodes), delayed_links,
                state.delayed_values, context, preparation)
        end
        active = map(synthesis -> synthesis in USED, owner.propagation.synthesis)
        return PreparedAlgorithmGraph(name, target, context, nodes, execution, delayed_links,
            inputs, outputs, state, baseline.connections, nothing), active
    finally
        empty!(TABLES)
        empty!(USED)
    end
end

function native_nodes(graph)
    count = Ref{Csize_t}(0)
    captured = graph.execution.captured.graph
    if BACKEND == "cuda"
        CUDA.CUDACore.cuGraphGetNodes(captured, C_NULL, count)
    else
        AMDGPU.HIP.hipGraphGetNodes(captured, C_NULL, count)
    end
    return Int(count[])
end

function frame_inputs(reference, dm_shape, k)
    dm_opd = Float32[3e-8sin(k * (0.15i + 0.09j)) for i in 1:dm_shape[1], j in 1:dm_shape[2]]
    pupil_opd = Float32[2e-8cos(k * (0.07i - 0.11j)) for i in axes(reference, 1), j in axes(reference, 2)]
    pupil_amplitude = reference .* Float32[0.7 + 0.2cos(k * (0.03i + 0.05j))^2
        for i in axes(reference, 1), j in axes(reference, 2)]
    return map(DeviceArray, (; dm_opd, pupil_opd, pupil_amplitude))
end

function stage_frame!(graph, frame)
    for name in keys(frame)
        AOG.copyto_graph_input!(graph, name, getproperty(frame, name))
    end
    return nothing
end

function check_replay!(graphs, frames, owner, active)
    synthesis = owner.propagation.synthesis
    published = graph_output(first(graphs), :intensity)
    @test published === graph_output(last(graphs), :intensity)
    outputs = (published, (getproperty(owner.outputs, PRODUCTS[i]) for i in findall(active))...)
    packed = Tuple(synthesis[i].workspace.packed_envelopes for i in findall(active))
    digest(array) = bytes2hex(sha256(reinterpret(UInt8, vec(Array(array)))))
    previous = nothing
    first_output = nothing
    for (frame_index, frame) in enumerate(frames)
        stage_frame!(first(graphs), frame)
        step_graph!(first(graphs))
        expected = map(digest, (outputs..., packed...))
        intensity = Array(published)
        @test all(image -> all(isfinite, image) && sum(image) > 0, map(Array, outputs))
        if previous === nothing
            first_output = first(expected)
        else
            @test norm(intensity - previous) / norm(previous) > 1e-6
        end
        previous = intensity
        B._with_prepared_device_execution_context(first(graphs).context) do
            for array in (outputs..., packed...)
                fill!(array, eltype(array)(NaN32))
            end
        end
        stage_frame!(last(graphs), frame)
        step_graph!(last(graphs))
        @test map(digest, (outputs..., packed...)) == expected
        @test all(graph -> graph_step_sequence(graph) == frame_index, graphs)
    end
    invalid = Array(first(frames).pupil_opd)
    invalid[1, 1] = NaN32
    invalid_frame = merge(first(frames), (pupil_opd=DeviceArray(invalid),))
    synchronize_uploads()
    for graph in graphs
        stage_frame!(graph, invalid_frame)
        @test_throws r"entrance OPD" step_graph!(graph)
        @test graph_failed(graph) && graph_step_sequence(graph) == length(frames)
        reset_graph!(graph)
        @test graph_step_sequence(graph) == 0 && all(iszero, Array(published))
        stage_frame!(graph, first(frames))
        step_graph!(graph)
        @test digest(published) == first_output && graph_step_sequence(graph) == 1
    end
    return nothing
end

function timed_frame!(graph, frame)
    start = time_ns()
    stage_frame!(graph, frame)
    step_graph!(graph)
    return time_ns() - start
end

function paired_timings(graphs, frames, samples, repetitions)
    ns = Array{UInt64}(undef, 2, samples, repetitions)
    for run in 1:repetitions
        for graph in graphs
            reset_graph!(graph)
        end
        for frame in frames, graph in graphs
            timed_frame!(graph, frame)
        end
        GC.gc(false)
        for sample in 1:samples
            frame = frames[mod1(sample, length(frames))]
            for index in (isodd(run + sample) ? (2, 1) : (1, 2))
                ns[index, sample, run] = timed_frame!(graphs[index], frame)
            end
        end
    end
    return ns
end

function measure_fitted(application, name, timing_path, samples, repetitions)
    fixture = fitted_inputs(application, name)
    println((; BACKEND, julia=VERSION, cpu=Sys.CPU_NAME, threads=Threads.nthreads(),
        proper=pkgversion(Proper), ka=pkgversion(KA),
        gpu_package=BACKEND == "cuda" ? pkgversion(CUDA) : pkgversion(AMDGPU),
        name, fixture.identity)); flush(stdout)
    prepare_start = time_ns()
    baseline = prepare_algorithm_graph(fixture.definition; target, execution=CapturedGraphExecution())
    baseline_preparation_s = (time_ns() - prepare_start) * 1e-9
    owner = AOG.prepared_graph_node(baseline, :scc)
    @test optical_sampling_m(owner) == Float32(1.5e-5)
    syntheses = owner.propagation.synthesis
    plans = map(synthesis -> synthesis.plan, syntheses)
    capture_start = time_ns()
    tables = map(PRODUCTS, syntheses) do product, synthesis
        if owner.selection !== nothing && first(owner.selection) !== Val(product)
            return nothing
        end
        DeviceArray([device_binding(envelope) for envelope in synthesis.envelopes])
    end
    synchronize_uploads()
    candidate, active = capture_with_tables(baseline, tables)
    candidate_capture_s = (time_ns() - capture_start) * 1e-9
    graphs = (baseline, candidate)
    nodes = map(native_nodes, graphs)
    @test active == map(table -> table !== nothing, tables)
    launches_removed = sum(length(table) - 1 for table in tables if table !== nothing)
    @test launches_removed > 0
    @test nodes[1] - nodes[2] == launches_removed
    println((; name, selection=owner.selection === nothing ? "full products" : "selected product",
        shape=first(plans).shape, anchors=first(plans).n_anchor, channels=length(first(plans).channels),
        paths=map(plan -> plan.n_path, plans), summation=first(plans).summation, active,
        bindings=map(table -> table === nothing ? 0 : length(table), tables),
        table_bytes=map(table -> table === nothing ? 0 : length(table) * sizeof(eltype(table)), tables), nodes,
        baseline_preparation_s, candidate_capture_s)); flush(stdout)
    GC.@preserve tables begin
        frames = ntuple(k -> frame_inputs(fixture.reference, fixture.dm_shape, k), 4)
        synchronize_uploads()
        check_replay!(graphs, frames, owner, active)
        println((; name, parity=:bitwise, frame_count=length(frames), invalid_input=true, reset=true))
        flush(stdout)
        if samples > 0
            ns = paired_timings(graphs, frames, samples, repetitions)
            open(timing_path, "a") do io
                for run in 1:repetitions, sample in 1:samples
                    frame = mod1(sample, length(frames))
                    println(io, "$BACKEND,$name,$run,$sample,$frame,$(ns[1, sample, run]),$(ns[2, sample, run])")
                end
            end
            for run in 1:repetitions
                base_ms, table_ms = ns[1, :, run] .* 1e-6, ns[2, :, run] .* 1e-6
                percentiles = [0.5, 0.9]
                println((; name, run, samples, base_ms=quantile(base_ms, percentiles),
                    table_ms=quantile(table_ms, percentiles), max_ms=map(maximum, (base_ms, table_ms)),
                    paired_ratio=quantile(table_ms ./ base_ms, [0.25, 0.5, 0.75])))
                flush(stdout)
            end
        end
    end
    return nothing
end

length(ARGS) in (5, 6) || error("usage: fitted_spectral.jl BACKEND APPLICATION scc|scc_unfringed OUTPUT.csv PAIRS [REPETITIONS]")
backend, application, name, timing_path, samples = ARGS[1:5]
repetitions = length(ARGS) == 6 ? parse(Int, ARGS[6]) : 3
if !isfile(timing_path) && parse(Int, samples) > 0
    write(timing_path, "backend,profile,repetition,pair,frame,baseline_ns,table_ns\n")
end
@testset "fitted $name $backend" begin
    measure_fitted(abspath(application), name, timing_path, parse(Int, samples), repetitions)
end
