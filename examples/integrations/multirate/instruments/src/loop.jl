# Opt-in private-array checks against the instrument repository. No device I/O.
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.AlgorithmGraphs: GraphCPUBudget, tune_graph_cpu, with_graph_budget
using AdaptiveOpticsSim.Backends
using FFTW, FITSIO, LinearAlgebra, SHA, YAML
import FilterGraphs as FG
import FilterGraphAlgorithms as FGA
import PipeWireAORTC
import PipeWireAO_jll

const IC = PipeWireAORTC.InstrumentConfiguration
const FEEDBACK = Symbol("constraint-feedback")
const RETURNED = Symbol("controller-constraint-feedback")
const CASES = (
    ("revolt-classic", "28110d510a842ad8f40050707202607389c9abc8b86f8606685a545c0e498ada"),
    ("revolt-copper", "0eb5e96ed60126cda68fb8e17c1e50b72dc034bcb10d30344f18e10e3600f964"),
)

function inputs_for(directory, digest)
    instrument = joinpath(directory, "instrument.yaml")
    document = YAML.load_file(instrument)
    mirror = only(values(document["deformable_mirrors"]))
    sensor = only(values(document["wavefront_sensors"]))
    declaration = joinpath(directory, "simulation", "definition.yaml")
    rtc = joinpath(directory, "rtc")
    source = joinpath(rtc, "graph.conf")
    parameters = joinpath(rtc, "parameters.yaml")
    bindings = YAML.load_file(parameters)["parameters"]
    # Pin the declarations and all FITS bytes in declared port order, including
    # repeated files. Use the exact axes from the controller's binding table.
    files = [instrument, joinpath(directory, mirror["description"]), declaration,
        joinpath(directory, "simulation", "production.yaml"), source, parameters]
    append!(files, (joinpath(rtc, b["path"]) for b in bindings))
    hashes = join(bytes2hex(open(sha256, f)) for f in files)
    bytes2hex(sha256(hashes)) == digest || error("instrument or calibration changed")
    @assert mirror["units"] == "µm OPD" && mirror["command_scale_m"] == 1e-6
    return (; declaration, rtc, source, bindings, detector=Tuple(sensor["detector_shape"]),
        scale=Float32(mirror["command_scale_m"]))
end

# Specialize the host preparation entry point without retaining a live
# accelerator, capture or FFT plan in the application package.
prepare_device_system(spec, target) = IC.prepare_system(spec.declaration; target)

function prepare_rtc(spec)
    graph = FG.prepare_graph(spec.source; algorithms=FGA.algorithms())
    formats = FG.parameter_formats(graph)
    parameters = map(spec.bindings) do binding
        port = Symbol(binding["port"])
        format = formats[port]
        pixels = FITS(joinpath(spec.rtc, binding["path"])) do file
            read(file[binding["hdu"]])
        end
        axes = get(binding, "axes", [1])
        values = axes == [1] ? pixels : permutedims(pixels, axes)
        @assert size(values) == format.shape
        return port => format.element_type.(values)
    end
    @assert Set(first.(parameters)) == Set(keys(formats))
    FG.replace_parameters!(graph, parameters...)
    prefix = get(ENV, "PIPEWIREAO_PREFIX", PipeWireAO_jll.artifact_dir)
    config = PipeWireAORTC.DeploymentConfiguration.decode(spec.source, prefix)
    law = only(n for n in config["filter.graph"]["nodes"]
        if n["label"] == "closed-loop-correction-f32")
    FG.replace_properties!(graph, law["name"] * ":closed" => true)
    buffer(f) = zeros(f.element_type, f.shape)
    inputs = map(buffer, FG.input_formats(graph))
    @assert Set(keys(inputs)) == Set((:raw, FEEDBACK))
    @assert size(inputs.raw) == spec.detector && eltype(inputs.raw) === UInt16
    return (; graph, inputs, outputs=map(buffer, FG.output_formats(graph)))
end

# One exposure per 2 ms. Register both ports. The feedback for the current
# interval is the previous command's constraint return, initially zero.
acquisition_id(domain, i) = FGA.SampleAcquisitionIdentity(ntuple(_ -> domain, 16), 1, i)
metadata(id, i, time) = FGA.SampleMetadata(i; acquisition_identity=id,
    timestamp_nanoseconds=time, terminal=true)

function control!(rtc, ::Nothing, i)
    result = FG.process!(rtc.outputs, rtc.graph, rtc.inputs)
    @assert result isa NamedTuple && all(values(result))
end

function control!(rtc, scheduled, i)
    raw, prior = acquisition_id(0x01, i), acquisition_id(0x02, i)
    start = (i - 1) * 2_000_000
    close = start + 2_000_000
    expected = NamedTuple{(:raw, FEEDBACK)}((raw, prior))
    @assert FG.schedule!(scheduled, raw, expected, close, close + 2_000_000, start) == :scheduled
    @assert FG.accept!(scheduled, FEEDBACK, raw, rtc.inputs[FEEDBACK],
        metadata(prior, i, start), start) == :accepted
    @assert isnothing(FG.poll!(rtc.outputs, scheduled, start))
    @assert FG.accept!(scheduled, :raw, raw, rtc.inputs.raw,
        metadata(raw, i, close), close) == :accepted
    decision = FG.poll!(rtc.outputs, scheduled, close)
    @assert decision.identity == raw && decision.outcome === :measurement
    @assert decision.decision_ns == close && !any(values(decision.missing_ports))
    @assert all(values(decision.availability))
end

function prepare_loop(plant, spec, port, scheduled)
    rtc = prepare_rtc(spec)
    owner = scheduled ? FG.prepare_scheduled_inputs(rtc.graph; buffer_depth=2) : nothing
    command = graph_input(plant, :pdm_command)
    @assert size(command) == size(rtc.outputs.demanded) == (277,)
    fill!(command, 0)
    return (; plant, spec, port, rtc, owner, command)
end

function exposure!(loop, i)
    (; plant, spec, port, rtc, owner, command) = loop
    step_graph!(plant)
    @assert graph_step_sequence(plant) == i
    pixels = graph_output(plant, port)
    submit_pixels!(rtc, owner, command, spec, pixels, i)
    return (; raw=rtc.inputs.raw, command, feedback=rtc.inputs[FEEDBACK],
        pupil=graph_output(plant, :pupil_opd))
end

# Both instruments use private, disjoint host buffers. Preserve the detector's
# axes and Julia's checked, ties-to-even conversion on every input type.
write_raw_pixels!(raw, pixels) = (raw .= round.(UInt16, pixels))

function write_raw_pixels!(raw::Matrix{UInt16}, pixels::Matrix{Float32})
    axes(raw) == axes(pixels) || throw(DimensionMismatch("detector and RTC axes differ"))
    # The caller owns pixels until both passes finish. Checking the rounded
    # values first keeps per-sample exceptions out of the vectorized store.
    valid = true
    @inbounds @simd for i in eachindex(pixels)
        value = round(pixels[i])
        valid &= (0f0 <= value) & (value <= Float32(typemax(UInt16)))
    end
    if !valid
        # Report the first invalid sample through the original checked path.
        return raw .= round.(UInt16, pixels)
    end
    @inbounds @simd for i in eachindex(raw, pixels)
        raw[i] = unsafe_trunc(UInt16, round(pixels[i]))
    end
    return raw
end

function submit_pixels!(rtc, owner, command, spec, pixels, i)
    @assert size(pixels) == spec.detector
    write_raw_pixels!(rtc.inputs.raw, pixels)
    control!(rtc, owner, i)
    @assert all(isfinite, rtc.outputs.demanded)
    @assert maximum(abs, rtc.outputs.demanded) <= 0.8f0
    copyto!(rtc.inputs[FEEDBACK], rtc.outputs[RETURNED])
    command .= spec.scale .* rtc.outputs.demanded
    return nothing
end

function trajectory!(plant, spec, port, scheduled; frames=12)
    loop = prepare_loop(plant, spec, port, scheduled)
    return map(1:frames) do i
        map(copy, exposure!(loop, i))
    end
end

const FRAMES = 200
const PREFIX = 12
const RANKED = GraphCPUBudget(workers=2)
const CANDIDATES = (GraphCPUBudget(), RANKED, GraphCPUBudget(fftw_threads=2),
    GraphCPUBudget(fftw_threads=4), GraphCPUBudget(workers=2, fftw_threads=2))

function load_plant(spec)
    system = IC.prepare_system(spec.declaration)
    @assert system.frame_period_s == 0.002f0
    port = Symbol(system.declaration.document["hil"]["frame_output"])
    # IC supplies the serial plant and its definition. Never advance a definition
    # shared with the active controller or a different timing candidate.
    return (; system.graph, port, definition=deepcopy(system.definition))
end

function open_loop_verifier(plant)
    (; graph, port) = plant
    # The fresh serial plant supplies moving open-loop detector products.
    # Include all 26 reference frames and the product checks in the tuning bill.
    expected = map(1:26) do _
        step_graph!(graph)
        copy(graph_output(graph, port))
    end
    verify(g, b) = graph_output(g, port) == expected[graph_step_sequence(g)]
    return verify
end

function run_frames!(history, stamps, loop, n)
    stamps[1] = time_ns()
    for i in 1:n
        products = exposure!(loop, i)
        # Snapshot borrowed arrays before the next command changes the plant.
        map(copyto!, history[i], products)
        stamps[i + 1] = time_ns()
    end
    return nothing
end

function reference(spec, frames=FRAMES)
    plant = load_plant(spec)
    expected = trajectory!(plant.graph, spec, plant.port, false; frames)
    @assert first(expected).raw != last(expected).raw
    @assert first(expected).command != last(expected).command
    @assert any(x -> any(!iszero, x.command), expected)
    return expected
end

function history_digest(expected)
    digest = SHA.SHA2_256_CTX()
    for frame in expected, product in frame
        SHA.update!(digest, reinterpret(UInt8, vec(product)))
    end
    return bytes2hex(SHA.digest!(digest))
end
