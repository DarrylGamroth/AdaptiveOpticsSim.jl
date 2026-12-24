function controller_graph()
    return FG.prepare_graph(joinpath(@__DIR__, "pyramid.conf");
        algorithms=(FGA.PyramidImageF32, FGA.DenseVectorReconstructorF32,
            FGA.LeakyIntegratorF32))
end

controller_outputs() = (output=FixedSizeVectorDefault{Float32}([0f0]),
    signal=zeros(Float32, 4, 2))

function apply_command!(plant, value)
    isfinite(value) || error("nonfinite tilt command")
    command = graph_input(plant.mirror, Val(:command))
    fill!(command, value)
    synchronize_product!(command)
    step_graph!(plant.mirror)
    return nothing
end

function probe!(plant, graph, command, sequence)
    apply_command!(plant, command)
    step_graph!(plant.composition)
    step_graph!(plant.pyramid)
    start!(plant.wfs, 0)
    frame = finish!(plant.wfs, plant.wfs_rate, plant.wfs.duration_ns)
    outputs = controller_outputs()
    result = FG.process!(outputs, graph, (image=permutedims(frame),),
        (image=FGA.SampleMetadata(sequence; terminal=true),))
    result isa NamedTuple && result.signal || error("calibration frame rejected")
    return outputs.signal
end

function calibration_product(method, specification, input)
    plan = AOC.prepare(method, specification)
    product = AOC.allocate_result(plan)
    AOC.process!(product, AOC.allocate_workspace(plan), plan, input)
    return product
end

# Cold, isolated train. Replaying calibration must not consume any live exposure.
function calibrate(t, resolution)
    plant = prepare_plant(t, 0, :native, Backends.HostComputeDevice(), resolution)
    graph = controller_graph()
    reference = probe!(plant, graph, 0.0f0, 1)
    FG.replace_parameters!(graph, Symbol("reference-signal") => reference)
    poke = Float32[1f-8]
    probes = calibration_product(AOC.ProbeBases.ZonalPushPull(poke), nothing, nothing)
    commands = AOC.ProbeBases.probe_commands(probes)
    responses = zeros(Float32, size(commands, 1), 8)
    for i in axes(commands, 1)
        responses[i, :] .= vec(probe!(plant, graph, commands[i, 1], i + 1))
    end
    interaction = calibration_product(AOC.InteractionMatrices.ZonalPushPull(poke),
        AOC.InteractionMatrices.ResponseSpecification(8), responses)
    inputs = StrokeWeightedReconstructorInputs(
        AOC.InteractionMatrices.interaction_matrix(interaction),
        Matrix{Float32}(I, 8, 8), Matrix{Float32}(I, 1, 1))
    plan = AOC.prepare(StrokeWeightedTikhonov(1; tikhonov_scale=0.0f0),
        ReconstructorSpecification(8, 1, Float32))
    result = AOC.allocate_result(plan)
    AOC.process!(result, nothing, plan, inputs)
    matrix = reconstructor(result)
    all(isfinite, matrix) && !all(iszero, matrix) || error("unobservable tilt calibration")
    return (; reference, matrix)
end

function prepare_controller(calibration)
    graph = controller_graph()
    FG.replace_parameters!(graph, Symbol("reference-signal") => calibration.reference,
        :reconstructor => calibration.matrix)
    owner = FG.prepare_scheduled_inputs(graph; buffer_depth=2, deadline_policy=:hold_last)
    return (; owner, outputs=controller_outputs())
end

# One camera supplies the sole required port, so logical and physical IDs coincide.
const WFS_DOMAIN = ntuple(_ -> 0x01, 16)
identity_for(sequence) = FGA.SampleAcquisitionIdentity(WFS_DOMAIN, 1, sequence)

function register!(rtc, t, now, sequence)
    identity = identity_for(sequence)
    close = now + period_ns(t.wfs)
    status = FG.schedule!(rtc.owner, identity, (image=identity,), close,
        close + model_nanoseconds(t.deadline), now)
    status == :scheduled || error("registration failed: $status")
    return nothing
end

function deliver_frame!(owner, now, sequence)
    s = owner.state
    metadata = s.readout
    isnothing(metadata) && error("missing WFS readout")
    sequence == s.received + 1 || error("duplicate or stale WFS delivery")
    identity = identity_for(sequence)
    metadata.acquisition_identity == identity || error("wrong physical WFS identity")
    close = schedule_timestamp(owner.timing.wfs, sequence) + schedule_period(owner.timing.wfs)
    metadata.timestamp_nanoseconds == model_nanoseconds(close) && now >= model_nanoseconds(close) ||
        error("WFS readout does not match shutter close")
    if sequence != owner.missing_sequence
        status = FG.accept!(owner.rtc.owner, :image, identity, owner.readout_frame, metadata, now)
        status in (:accepted, :late) || error("WFS arrival rejected: $status")
        s.delivered += 1
        s.late += status === :late
    end
    s.received = sequence
    s.readout = nothing
    return nothing
end

# A deadline can coincide with the next readout. Retire the older acquisition
# first, keeping each poll associated with its own operation occurrence.
function decide!(owner, now, sequence)
    s = owner.state
    sequence <= s.retired && return
    rtc = owner.rtc
    wake = FG.next_poll_ns(rtc.owner)
    (isnothing(wake) || wake > now) && return
    sequence == s.retired + 1 || error("out-of-order controller decision")
    decision = FG.poll!(rtc.outputs, rtc.owner, now)
    isnothing(decision) && error("scheduled window failed to retire")
    decision.identity == identity_for(sequence) || error("wrong controller acquisition")
    s.retired = sequence
    if decision.outcome === :hold_last
        s.held += 1
        return
    end
    decision.outcome === :measurement && decision.availability.output ||
        error("controller failed: $(decision.failure)")
    iszero(s.pending) || error("pending command slot occupied")
    s.pending = sequence
    s.demand = only(rtc.outputs.output)
    isfinite(s.demand) || error("invalid controller output")
    return nothing
end

function adopt!(owner, now)
    s = owner.state
    s.released || error("command became effective before release")
    apply_command!(owner.plant, s.demand)
    s.applied = s.demand
    s.applied_ns = now
    s.updates += 1
    s.pending = 0
    s.effective = s.released = false
    s.refresh = true
    return nothing
end
