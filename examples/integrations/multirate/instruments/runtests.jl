# Opt-in private-array checks against the instrument repository. No device I/O.
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.AlgorithmGraphs: GraphCPUBudget, tune_graph_cpu, with_graph_budget
using FFTW, FITSIO, LinearAlgebra, SHA, Test, YAML
import FilterGraphs as FG
import FilterGraphAlgorithms as FGA
import PipeWireAORTC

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
    config = PipeWireAORTC.DeploymentConfiguration.decode(spec.source, "/opt/pipewireao")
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
    @assert size(pixels) == spec.detector
    # The instrument arrays and controller share the row and column axes.
    rtc.inputs.raw .= round.(UInt16, pixels)
    control!(rtc, owner, i)
    @assert all(isfinite, rtc.outputs.demanded)
    @assert maximum(abs, rtc.outputs.demanded) <= 0.8f0
    copyto!(rtc.inputs[FEEDBACK], rtc.outputs[RETURNED])
    command .= spec.scale .* rtc.outputs.demanded
    return (; raw=rtc.inputs.raw, command, feedback=rtc.inputs[FEEDBACK],
        pupil=graph_output(plant, :pupil_opd))
end

function trajectory!(plant, spec, port, scheduled; frames=12)
    loop = prepare_loop(plant, spec, port, scheduled)
    return map(1:frames) do i
        map(copy, exposure!(loop, i))
    end
end

function exercise(spec)
    system = IC.prepare_system(spec.declaration)
    @assert system.frame_period_s == 0.002f0
    port = Symbol(system.declaration.document["hil"]["frame_output"])
    # Bind independent arrays for the same immutable CPU prescription.
    template = deepcopy(system.definition)
    factory() = deepcopy(template)
    truth = trajectory!(system.graph, spec, port, false)
    @test first(truth).raw != last(truth).raw
    @test first(truth).command != last(truth).command
    @test any(x -> any(!iszero, x.command), truth)
    profile = AlgorithmGraphs.profile_graph_costs(factory, factory(); workers=2)
    execution = ThreadedGraphExecution(2; scheduling=:ranked, profile)
    ranked = prepare_algorithm_graph(factory(); execution)
    @test trajectory!(ranked, spec, port, true) == truth

    # Hold numerical libraries at one to require bitwise detector parity.
    # Compare moving, seeded open-loop frames on disposable graphs only.
    reference = prepare_algorithm_graph(factory())
    expected = map(1:26) do _
        step_graph!(reference)
        copy(graph_output(reference, port))
    end
    @test first(truth).raw == round.(UInt16, first(expected))
    @test any(i -> truth[i].raw != round.(UInt16, expected[i]), 2:length(truth))
    verify(g, b) = graph_output(g, port) == expected[graph_step_sequence(g)]
    choice = tune_graph_cpu(factory, factory(), (GraphCPUBudget(), GraphCPUBudget(workers=2));
        max_cores=2, max_graph_bytes=2^30, verify, warmup=5, samples=21)
    with_graph_budget(choice) do
        selected = prepare_algorithm_graph(factory(); execution=choice)
        @test trajectory!(selected, spec, port, true) == truth
    end
    println("Detector ", spec.detector, ", selected workers ", choice.budget.workers,
        ", peak command in metres ", maximum(x -> maximum(abs, x.command), truth))
end

function check_instruments(root, names)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        FFTW.set_num_threads(1)
        BLAS.set_num_threads(1)
        all(name -> any(c -> first(c) == name, CASES), names) || error("unknown instrument")
        for (name, digest) in CASES
            isempty(names) || name in names || continue
            @testset "$name closed loop" begin
                exercise(inputs_for(joinpath(root, name), digest))
            end
        end
    finally
        FFTW.set_num_threads(fft)
        BLAS.set_num_threads(blas)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    isempty(ARGS) && error("supply the adaptive-optics-simulations checkout")
    check_instruments(abspath(first(ARGS)), ARGS[2:end])
end
