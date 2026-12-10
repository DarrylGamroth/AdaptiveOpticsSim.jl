# Replay published GPI 2 graph outputs and measure completed simulation frames.
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.AlgorithmGraphs: prepared_graph_node
using AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, Proper, YAML
using LinearAlgebra, Statistics, TOML
import AdaptiveOpticsSim.Backends

length(ARGS) in (6, 7) || error("usage: replay.jl cpu|cuda|amdgpu SIMULATIONS RUN_DIR CPU_REFERENCE|- FRAMES WARMUP [PUPIL_SIDE]")
const BACKEND, SIMULATIONS, RUN_DIRECTORY, CPU_REFERENCE = ARGS[1:4]
const SAMPLES = parse(Int, ARGS[5])
const WARMUP = parse(Int, ARGS[6])
const PUPIL_SIDE = length(ARGS) == 7 ? parse(Int, ARGS[7]) : 240
const INSTRUMENT = PipeWireAORTC.InstrumentConfiguration
const PROPER_EXTENSION = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
const TRAIN_MODE = Ref(:ordinary)
const SINGLE_TRAIN_MODEL = "pwfs-dm-planes"
const PWFS_PRODUCTS = (:relay_field, :pwfs_pupil_field, :photon_rate)
const CONFIGURED_PRODUCTS = (:science_relay_field, :science_relay_intensity, :photon_rate)
const COMPLEX_PRODUCTS = (:relay_field, :pwfs_pupil_field, :science_relay_field)
const POKES = (0f0, 1f0, -1f0)

if BACKEND == "cuda"
    import CUDA
    const ACCELERATOR = CUDA
    const DEVICE_ARRAY = CUDA.CuArray
    const ALLOC_STATS = CUDA.CUDACore.alloc_stats
elseif BACKEND == "amdgpu"
    import AMDGPU
    const ACCELERATOR = AMDGPU
    const DEVICE_ARRAY = AMDGPU.ROCArray
    const ALLOC_STATS = AMDGPU.alloc_stats
else
    @assert BACKEND == "cpu"
    const ACCELERATOR = nothing
    const ALLOC_STATS = nothing
end

# Use the production builder before whole-graph capture, with process-local
# admission at the authored 480-point grid where automatic admission is off.
if abspath(PROGRAM_FILE) == @__FILE__
    function PROPER_EXTENSION._prepare_train_execution(owner::PROPER_EXTENSION.OpticalTrainOwner,
            target::Backends.AbstractComputeDevice)
        TRAIN_MODE[] === :ordinary && return nothing
        return PROPER_EXTENSION._prepare_train_execution(owner, target, Val(:enabled))
    end
end

function plant(definition, model, mode, settings, target, execution)
    TRAIN_MODE[] = mode
    system = INSTRUMENT.prepare_system(definition; simulation_graph=model, settings, target, execution)
    graph = system.graph
    node = model == SINGLE_TRAIN_MODEL ? :pwfs_relay : :science_relay
    owner = PROPER_EXTENSION._scalar_train(prepared_graph_node(graph, node))
    @assert ACCELERATOR === nothing || captured_graph_node_count(graph) > 10
    if mode === :prepared && owner.workspace.execution === nothing
        @assert model != SINGLE_TRAIN_MODEL "sampled-DM relay did not admit prepared propagation"
        return nothing
    end
    @assert (owner.workspace.execution !== nothing) == (mode === :prepared)
    return graph
end

function inventory(definition, settings)
    declaration = INSTRUMENT.load_simulation(definition)
    selected = INSTRUMENT.settings(declaration, settings)
    results = map(sort!(collect(keys(declaration.graphs)))) do model
        document = INSTRUMENT.graph_document(declaration, selected; simulation_graph=model)
        relays = filter(node -> startswith(node["type"], "proper_"), document["nodes"])
        @assert length(relays) <= 1
        return (; model, proper_nodes=map(relays) do node
            (; name=node["name"], wavelength_um=node["config"]["wavelength_um"],
                output_quantity=get(node["config"], "output_quantity", "intensity"),
                steps=length(node["config"]["steps"]))
        end)
    end
    return results
end

function stage_command!(graph, amplitude)
    Backends._with_prepared_device_execution_context(graph.context) do
        for (name, index, poke_m) in ((:woofer, 40, 2f-8), (:tweeter, 900, 3f-8),
                (:tiptilt, 1, 2f-8))
            destination = graph_input(graph, name)
            command = zeros(Float32, size(destination))
            command[index] = amplitude * poke_m
            copyto!(destination, command)
        end
        Backends._synchronize_prepared_device_execution_context!(graph.context)
    end
    return nothing
end

function check_frame(graph)
    frame = Array(graph_output(graph, :frame))
    @assert size(frame) == (242, 240) && eltype(frame) === UInt16
    @assert maximum(frame) <= 16383 && all(iszero, @view frame[241:242, :])
    return nothing
end

function stage_atmosphere!(graph, model, mode)
    # CPU and accelerator RNGs map the same seed to different phase screens.
    # Reuse the CPU realization, following the instrument's CUDA integration test.
    atmosphere = prepared_graph_node(graph, :atmosphere).atmosphere
    Backends._with_prepared_device_execution_context(graph.context) do
        for (index, layer) in pairs(atmosphere.layers)
            screen = layer.generator.state.phase_rad
            filename = "$model-atmosphere-layer-$index.bin"
            if CPU_REFERENCE == "-" && mode === :ordinary
                write(joinpath(RUN_DIRECTORY, filename), Array(screen))
            else
                reference_directory = CPU_REFERENCE == "-" ? RUN_DIRECTORY : CPU_REFERENCE
                phase = read!(joinpath(reference_directory, filename), Array{eltype(screen)}(undef, size(screen)))
                copyto!(screen, phase)
            end
        end
        Backends._synchronize_prepared_device_execution_context!(graph.context)
    end
    return nothing
end

function product_values(graph, product)
    if product === :science_relay_field
        # The configured graph publishes intensity. Read the final raw field
        # from its actual Proper owner only in the offline parity window.
        relay = prepared_graph_node(graph, :science_relay)
        return relay.workspace.wavefront.field
    end
    return graph_output(graph, product)
end

function snapshots(graph, products, model, mode; observe=nothing)
    reset_graph!(graph)
    stage_atmosphere!(graph, model, mode)
    result = Dict{Tuple{Symbol, Int}, Matrix}()
    atmospheric_opd_error = 0.0
    for (index, poke) in pairs(POKES)
        stage_command!(graph, poke)
        step_graph!(graph)
        @assert graph_step_sequence(graph) == index
        check_frame(graph)
        isnothing(observe) || observe(graph, model, index)
        atmospheric_opd = Array(graph_output(graph, :atmosphere_opd))
        filename = "$model-atmosphere-opd-$index.bin"
        if CPU_REFERENCE == "-" && mode === :ordinary
            write(joinpath(RUN_DIRECTORY, filename), atmospheric_opd)
        else
            reference_directory = CPU_REFERENCE == "-" ? RUN_DIRECTORY : CPU_REFERENCE
            reference = read!(joinpath(reference_directory, filename), similar(atmospheric_opd))
            atmospheric_opd_error = max(atmospheric_opd_error,
                norm(atmospheric_opd - reference) / norm(reference))
        end
        for product in products
            values = Array(product_values(graph, product))
            @assert all(isfinite, values)
            @assert eltype(values) === (product in COMPLEX_PRODUCTS ? ComplexF32 : Float32)
            result[(product, index)] = values
            write(joinpath(RUN_DIRECTORY, "$model-$mode-$product-$index.bin"), values)
        end
    end
    if model == SINGLE_TRAIN_MODEL
        for index in eachindex(POKES)
            relay = result[(:relay_field, index)]
            pupil = result[(:pwfs_pupil_field, index)]
            indices = (fld(size(relay, 1), 2) - fld(size(pupil, 1), 2)) .+ axes(pupil, 1)
            @assert pupil == permutedims(relay[indices, indices], (2, 1))
            @assert flux(pupil) <= flux(relay) * (1 + 8eps(Float32))
        end
    end
    @assert difference(result[(:photon_rate, 2)], result[(:photon_rate, 3)]).relative_l2 > 1e-5
    @assert atmospheric_opd_error <= 2e-5 atmospheric_opd_error
    return result, atmospheric_opd_error
end

flux(x::AbstractMatrix{Float32}) = sum(Float64, x)
flux(x::AbstractMatrix{ComplexF32}) = sum(z -> abs2(ComplexF64(z)), x)

function difference(actual, expected)
    expected_flux = flux(expected)
    @assert expected_flux > 0
    actual_flux = flux(actual)
    actual64, expected64 = widen.(actual), widen.(expected)
    error = actual64 - expected64
    return (; relative_l2=norm(error) / norm(expected64),
        relative_max=maximum(abs, error) / maximum(abs, expected64),
        relative_flux=abs(actual_flux - expected_flux) / expected_flux,
        actual_flux, expected_flux, shape=collect(size(actual)))
end

function compare_products(actual, reference, model, mode, comparison)
    return map(sort!(collect(keys(actual)))) do key
        product, sample = key
        values = actual[key]
        expected = if reference === nothing
            path = joinpath(CPU_REFERENCE, "$model-ordinary-$product-$sample.bin")
            read!(path, similar(values))
        else
            reference[key]
        end
        result = difference(values, expected)
        relative_error_limit, flux_error_limit = comparison == "cpu" ? (5e-4, 5e-5) : (1e-4, 2e-5)
        evidence = (; model, mode=string(mode), comparison, product=string(product), sample, result...)
        @assert max(result.relative_l2, result.relative_max) <= relative_error_limit evidence
        @assert result.relative_flux <= flux_error_limit evidence
        return evidence
    end
end

device_counts(::Nothing) = (0, 0)
device_counts(counter) = (counter.alloc_bytes, counter.alloc_count)

function allocation_samples(graph, count)
    rows = Vector{NTuple{4, Int}}(undef, count)
    for index in eachindex(rows)
        device_bytes, device_allocations = device_counts(ALLOC_STATS)
        before = Base.gc_num()
        step_graph!(graph)
        after = Base.gc_num()
        next_device_bytes, next_device_allocations = device_counts(ALLOC_STATS)
        diff = Base.GC_Diff(after, before)
        rows[index] = (diff.allocd, Base.gc_alloc_count(diff),
            next_device_bytes - device_bytes, next_device_allocations - device_allocations)
    end
    return rows
end

function measure(graph, allocation_frames=16)
    reset_graph!(graph)
    stage_command!(graph, last(POKES))
    for _ in 1:WARMUP
        step_graph!(graph)
    end
    times = Vector{Int}(undef, SAMPLES)
    for index in eachindex(times)
        started = time_ns()
        # The public synchronous step publishes a frame after the captured
        # stream has completed. Commands and host snapshots stay outside it.
        step_graph!(graph)
        times[index] = time_ns() - started
    end
    allocation_samples(graph, 2)
    counts = allocation_samples(graph, allocation_frames)
    @assert graph_step_sequence(graph) == WARMUP + SAMPLES + 2 + allocation_frames
    return (; elapsed_ns=times, median_ns=median(times), p90_ns=quantile(times, 0.9),
        maximum_ns=maximum(times), captured_nodes=captured_graph_node_count(graph),
        allocations=map(collect, counts))
end

function with_plant(operation, definition, model, mode, settings, target, execution)
    graph = plant(definition, model, mode, settings, target, execution)
    result = graph === nothing ? nothing : operation(graph)
    graph = nothing
    GC.gc()
    ACCELERATOR === nothing || ACCELERATOR.reclaim()
    return result
end

function run_model(definition, model, products, settings, target, execution)
    parity_settings = merge(settings, (atmosphere=(wind_speed_m_s=[0.0],),))
    ordinary = nothing
    comparisons = NamedTuple[]
    observations = NamedTuple[]
    modes = Symbol[]
    for mode in (:ordinary, :prepared)
        println(stderr, model, " ", mode, " parity")
        flush(stderr)
        parity = with_plant(definition, model, mode, parity_settings, target, execution) do graph
            snapshots(graph, products, model, mode)
        end
        if parity === nothing
            println(stderr, model, " prepared builder declined the authored grid with its 128 MiB cache budget")
            flush(stderr)
            continue
        end
        push!(modes, mode)
        output, atmospheric_opd_error = parity
        for (product, sample) in sort!(collect(keys(output)))
            values = output[(product, sample)]
            total = flux(values)
            @assert total > 0
            push!(observations, (; mode=string(mode), product=string(product), sample,
                total, shape=collect(size(values)), atmospheric_opd_error))
        end
        if mode === :ordinary
            ordinary = output
        else
            append!(comparisons, compare_products(output, ordinary, model, mode, "ordinary"))
        end
        CPU_REFERENCE == "-" || append!(comparisons, compare_products(output, nothing, model, mode, "cpu"))
    end
    timings = NamedTuple[]
    for (block, order) in pairs((modes, reverse(modes)))
        for mode in order
            println(stderr, model, " ", mode, " timing block ", block)
            flush(stderr)
            stats = with_plant(measure, definition, model, mode, settings, target, execution)
            @assert stats !== nothing
            push!(timings, (; block, mode=string(mode), stats...))
        end
    end
    return (; model, prepared_admitted=:prepared in modes, comparisons, observations, timings)
end

function main()
    @assert Threads.nthreads() == 1 && SAMPLES > 0 && WARMUP > 0
    BLAS.set_num_threads(1)
    target, execution = if ACCELERATOR === nothing
        Backends.HostComputeDevice(), StreamGraphExecution()
    else
        @assert ACCELERATOR.functional()
        ACCELERATOR.allowscalar(false)
        Backends.compute_device(DEVICE_ARRAY(zeros(Float32, 1))), CapturedGraphExecution()
    end
    root = joinpath(SIMULATIONS, "gpi2")
    configured = YAML.load_file(joinpath(root, "simulation", "configuration.yaml"))["plant"]
    model = configured["graph"]
    @assert model == "optical-reference"
    definition = joinpath(root, configured["definition"])
    settings = (pupil_resolution=PUPIL_SIDE, optics=(resolution=2PUPIL_SIDE,))
    graph_inventory = inventory(definition, settings)
    measurements = map(((SINGLE_TRAIN_MODEL, PWFS_PRODUCTS), (model, CONFIGURED_PRODUCTS))) do (name, products)
        result = run_model(definition, name, products, settings, target, execution)
        open(joinpath(RUN_DIRECTORY, "$name.toml"), "w") do io
            TOML.print(io, as_toml(result); sorted=true)
        end
        return result
    end
    metadata = (; backend=BACKEND, target=string(target), julia=string(VERSION),
        runtime=string(pkgversion(AdaptiveOpticsSim)), proper=string(pkgversion(Proper)),
        instrument_compiler=string(pkgversion(PipeWireAORTC)),
        accelerator=ACCELERATOR === nothing ? "none" : string(pkgversion(ACCELERATOR)),
        execution=string(typeof(execution)), definition, pupil_side=PUPIL_SIDE, relay_side=2PUPIL_SIDE,
        sample_frames=SAMPLES, warmup_frames=WARMUP, parity_wind_m_s=0.0,
        allocation_columns=["julia_bytes", "julia_allocations", "device_bytes", "device_allocations"])
    TOML.print(stdout, as_toml((; metadata, graph_inventory, measurements)); sorted=true)
end

as_toml(x) = x
as_toml(x::NamedTuple) = Dict(string(key) => as_toml(value) for (key, value) in pairs(x))
as_toml(x::Union{Tuple, AbstractVector}) = map(as_toml, collect(x))

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
