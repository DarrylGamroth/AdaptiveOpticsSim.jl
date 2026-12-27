const DEFAULT_RESOLUTION = 8
const DIAMETER = 1.0f0
const WAVELENGTH = 750.0f-9
const IRRADIANCE = 2.0f8
const RATE_SCHEMA = "multirate.cell-photons-per-second.f32/1"
const OPD_SCHEMA = "multirate.pupil-opd-metres.f32/1"

# Graph steps wait on their own streams. Publish writes made outside those
# streams before another owner reads or overwrites the same product.
synchronize_product!(array) = KA.synchronize(KA.get_backend(array))

plant_input(::Backends.HostComputeDevice, values) = values
function plant_input(target, values)
    dest = Backends.allocate_device_array(target, eltype(values), size(values)...)
    copyto!(dest, values)
    synchronize_product!(dest)
    return dest
end

host_frame!(::Nothing, frame) = frame
function host_frame!(staging, frame)
    copyto!(staging, frame)
    synchronize_product!(frame)
    return staging
end

function prepare_atmosphere(t, seed, target=Backends.HostComputeDevice(),
        resolution=DEFAULT_RESOLUTION; trace_frames=0)
    node = multilayer_atmosphere_opd_node(:air; resolution,
        telescope_diameter_m=DIAMETER, r0=2.0, reference_wavelength_m=500e-9,
        L0=30.0, fractional_cn2=(0.7, 0.3), wind_speed=(5.0, 9.0),
        wind_direction_deg=(0.0, 90.0), altitude=(0.0, 5000.0),
        layer_ids=(:ground, :high), sample_at=:midpoint,
        atmosphere_step=model_duration_seconds(schedule_period(t.source)),
        rng_seed=seed, atmosphere_opd_schema=OPD_SCHEMA)
    return prepare_algorithm_graph(algorithm_graph((node,);
        outputs=(graph_output(:opd, :air => :atmosphere_opd),)); target, trace_frames)
end

function prepare_mirror(target, resolution; trace_frames=0)
    # One static tilt coordinate. A command in metres gives ±command at the edges.
    tilt = Float32[(2i - resolution - 1) / (resolution - 1)
        for i in 1:resolution, j in 1:resolution]
    node = deformable_mirror_surface_node(:dm; resolution,
        telescope_diameter_m=DIAMETER, actuator_count=1,
        pdm_command_schema="multirate.tilt-metres.f32/1", surface_opd_schema=OPD_SCHEMA,
        actuator_coordinates_schema="multirate.coordinates.f32/1",
        influence_functions_schema="multirate.tilt.f32/1")
    command = plant_input(target, zeros(Float32, 1))
    coordinates = plant_input(target, zeros(Float32, 2, 1))
    influences = plant_input(target, reshape(tilt, resolution^2, 1))
    return prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:command, :dm => :pdm_command, command),),
        parameters=(sparse_parameter(:dm => :actuator_coordinates, coordinates),
            sparse_parameter(:dm => :influence_functions, influences)),
        outputs=(graph_output(:surface, :dm => :surface_opd),)); target, trace_frames)
end

function prepare_pupil(air, mirror, target, resolution; trace_frames=0)
    node = pupil_opd_composition_node(:sum; resolution,
        uncompensated_opd_schema=OPD_SCHEMA, surface_opd_schema=OPD_SCHEMA,
        pupil_opd_schema=OPD_SCHEMA)
    return prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:air, :sum => :uncompensated_opd, graph_output(air, Val(:opd))),
            graph_input(:mirror, :sum => :surface_opd, graph_output(mirror, Val(:surface)))),
        outputs=(graph_output(:opd, :sum => :pupil_opd),)); target, trace_frames)
end

function prepare_pyramid(opd; trace_frames=0)
    target = compute_device(opd)
    resolution = size(opd, 1)
    node = pyramid_rate_node(:pyramid; resolution, telescope_diameter_m=DIAMETER,
        pupil_samples=2, modulation=0, diffraction_padding=2,
        source_wavelength_m=WAVELENGTH, source_photon_irradiance_m2_s=IRRADIANCE,
        opd_schema=OPD_SCHEMA, photon_rate_schema=RATE_SCHEMA)
    return prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:opd, :pyramid => :opd, opd),),
        outputs=(graph_output(:rate, :pyramid => :photon_rate),)); target, trace_frames)
end

function prepare_science(pupil, ::Val{:native}; trace_frames=0)
    target = compute_device(opd_map(pupil))
    source = Source(; band=:custom, wavelength=WAVELENGTH, photon_irradiance=IRRADIANCE,
        radiometry=PhysicalPhotonIrradianceSource(), T=Float32)
    field = ElectricField(pupil, source; zero_padding=1)
    formation = prepare_pupil_field(pupil, source, field)
    synchronize_product!(field_values(field))
    node = optical_train_node(:focus, FraunhoferPropagation(field);
        input_schema="multirate.field.c32/1", output_schema=RATE_SCHEMA, output=IntensityMap)
    graph = prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:field, :focus => :input, field_values(field)),),
        outputs=(graph_output(:rate, :focus => :output),)); target, trace_frames)
    return (; graph, pupil, field, formation, rate=graph_output(graph, Val(:rate)))
end

function prepare_science(pupil, ::Val{:proper}; trace_frames=0)
    target = compute_device(opd_map(pupil))
    resolution = size(opd_map(pupil), 1)
    # A unit-magnification sampled entrance and an ideal lens to focus.
    config = (; resolution, pupil_resolution=resolution, diameter_m=Float64(DIAMETER),
        wavelength_um=0.75, steps=((op="lens", focal_length_m=2.0),
            (op="propagate", distance_m=2.0)))
    node = proper_optical_train_node_factory(; T=Float32)(:focus, config, (;))
    graph = prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:opd, :focus => :pupil_opd, opd_map(pupil)),
            graph_input(:amplitude, :focus => :pupil_amplitude, pupil_amplitude(pupil))),
        outputs=(graph_output(:intensity, :focus => :output),)); target, trace_frames)
    rate = fill!(similar(opd_map(pupil)), 0)
    synchronize_product!(rate)
    return (; graph, pupil, field=nothing, formation=nothing, rate)
end

function propagate_science!(science)
    if isnothing(science.field)
        step_graph!(science.graph)
        intensity = graph_output(science.graph, Val(:intensity))
        # Proper's unitary propagation preserves the sum of relative intensity.
        scale = IRRADIANCE * (DIAMETER / size(science.rate, 1))^2
        science.rate .= intensity .* scale
        synchronize_product!(science.rate)
    else
        fill_electric_field!(science.field, science.pupil, science.formation)
        synchronize_product!(field_values(science.field))
        step_graph!(science.graph)
    end
    return nothing
end

# Prepare the two callbacks once. Capturing the entire optical owner in a
# fresh closure at every refresh boxes its fields at the submission boundary.
mutable struct FieldSubmission{S,H}
    const science::S
    const handoff::H
    stamp::ModelTimestamp
end

struct WaitForField{H}
    handoff::H
end

@inline function (submit::FieldSubmission)(execution, nodes)
    science = submit.science
    try
        fill_electric_field_async!(science.field, science.pupil, science.formation)
        signal_ready!(submit.handoff)
    catch cause
        id = graph_step_sequence(science.graph) + UInt64(1)
        throw(science_failure(submit.stamp, id, cause))
    end
    return nothing
end

@inline (wait::WaitForField)(execution, nodes) = await_ready!(wait.handoff)

field_prefix!(::Nothing, stamp) = nothing

function field_prefix!(submit::FieldSubmission, stamp)
    # Only the submitting task sets the diagnostic stamp. It is read by
    # the synchronous launch callback, never by an outstanding device kernel.
    graph = submit.science.graph
    try
        AlgorithmGraphs.GraphCore._check_graph_submission(graph.state)
    catch cause
        throw(science_failure(stamp, graph_step_sequence(graph) + UInt64(1), cause))
    end
    submit.stamp = stamp
    return submit
end

function science_failure(stamp, id, cause)
    failure = Simulations.SimulationFailure(stamp, :boundary, :science_rate, 0, id)
    return SimulationError(failure, cause)
end

function advance_science!(plant)
    if !isnothing(plant.handoff)
        # Only the external field is shared. Each graph owns all its outputs.
        ticket = submit_branch!(plant.field_wait, plant.science.graph)
        wait_graph_step!(ticket)
        return nothing
    end
    if plant.placement.host_science
        source = graph_output(plant.composition, Val(:opd))
        host_frame!(opd_map(plant.science.pupil), source)
    end
    propagate_science!(plant.science)
    return nothing
end

# One sticky flag per active shutter. Only a failed trajectory can set it.
# Clear it at every start, before the first contributing interval.
rate_status(::Backends.HostComputeDevice, rate) = nothing
function rate_status(::Backends.AcceleratorComputeDevice, rate)
    return (; device=similar(rate, UInt32, 1, 1), host=zeros(UInt32, 1, 1))
end

@kernel function integrate_rate!(weighted, invalid, @Const(rate), dt)
    i = @index(Global, Linear)
    value = @inbounds rate[i]
    if isfinite(value) && value >= 0
        @inbounds weighted[i] += Float64(value) * dt
    else
        @inbounds KA.@atomic invalid[1] = UInt32(1)
    end
end

function add_rate!(weighted, ::Nothing, rate, dt)
    all(x -> isfinite(x) && x >= 0, rate) || error("invalid photon rate")
    weighted .+= Float64.(rate) .* dt
    return nothing
end

function add_rate!(weighted, status, rate, dt)
    context = Backends._current_device_execution_context(rate)
    backend = KA.get_backend(rate)
    n = length(rate)
    if isnothing(context)
        integrate_rate!(backend, 128)(weighted, status.device, rate, dt; ndrange=n)
    else
        # Pass the same group size at launch. A static KA kernel allocates
        # on the CUDA prepared path even with packed device arguments.
        Backends._with_packed_arguments(weighted, status.device, rate, dt) do args...
            integrate_rate!(backend)(args...; ndrange=n, workgroupsize=128)
        end
    end
    # Retain both arrays through the status transfer on the launching stream.
    Backends._read_prepared_device_buffer!(context, status.host, status.device)
    iszero(only(status.host)) || error("invalid photon rate")
    return nothing
end

mutable struct Exposure{G,W,S}
    detector::G
    weighted::W
    status::S
    duration_ns::Int64
    start_ns::Int64
    cursor_ns::Int64
    open::Bool
end

function prepare_exposure(rate, duration, pixel_scale; trace_frames=0)
    node = ccd_acquisition_node(:ccd; rows=size(rate, 1), columns=size(rate, 2),
        pixel_scale_arcsec=pixel_scale, wavelength_m=WAVELENGTH,
        exposure_duration_s=model_duration_seconds(duration), quantum_efficiency=1,
        rng_seed=17, photon_noise=false, photon_rate_schema=RATE_SCHEMA,
        frame_schema="multirate.electrons-xy.f32/1")
    target = compute_device(rate)
    weighted = fill!(similar(rate, Float64), 0)
    mean_rate = fill!(similar(rate), 0)
    synchronize_product!(mean_rate)
    graph = prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:mean, :ccd => :photon_rate, mean_rate),),
        outputs=(graph_output(:frame, :ccd => :frame),)); target, trace_frames)
    return Exposure(graph, weighted, rate_status(target, rate),
        model_nanoseconds(duration), 0, 0, false)
end

function start!(exposure::Exposure, now)
    exposure.open && error("overlapping shutters")
    isnothing(exposure.status) || fill!(exposure.status.device, UInt32(0))
    fill!(exposure.weighted, 0)
    synchronize_product!(exposure.weighted)
    exposure.start_ns = exposure.cursor_ns = now
    exposure.open = true
    return nothing
end

# A held rate is valid until the next optical change or shutter close.
function accumulate!(exposure::Exposure, rate, now)
    exposure.open || return
    dt = now - exposure.cursor_ns
    0 <= dt && now - exposure.start_ns <= exposure.duration_ns ||
        error("invalid shutter coverage")
    iszero(dt) && return
    axes(rate) == axes(exposure.weighted) || throw(DimensionMismatch("rate grid changed"))
    add_rate!(exposure.weighted, exposure.status, rate, dt)
    exposure.cursor_ns = now
    return nothing
end

function finish!(exposure::Exposure, rate, now)
    exposure.open && now - exposure.start_ns == exposure.duration_ns ||
        error("incomplete exposure")
    accumulate!(exposure, rate, now)
    destination = graph_input(exposure.detector, Val(:mean))
    destination .= exposure.weighted ./ exposure.duration_ns
    synchronize_product!(destination)
    step_graph!(exposure.detector)
    exposure.open = false
    return graph_output(exposure.detector, Val(:frame))
end

# These two complete subgraphs already bind their exact products. The parent
# only owns scheduling. Both read the same frozen OPD and write private rates.
struct RateBranch{F,B,G}
    advance!::F
    branch::B
    graph::G
end

AlgorithmGraphs.graph_node_ports(::Type{RateBranch}, config) = ()
function AlgorithmGraphs.prepare_graph_node(::Type{RateBranch}, config, props,
        inputs::NamedTuple, outputs::NamedTuple, parameters::NamedTuple,
        target::Backends.HostComputeDevice)
    return config
end
AlgorithmGraphs.step_graph_node!(owner::RateBranch) = owner.advance!(owner.branch)
AlgorithmGraphs.reset_graph_node!(owner::RateBranch) = reset_graph!(owner.graph)

function rate_definition(pyramid, science)
    wfs = RateBranch(step_graph!, pyramid, pyramid)
    camera = RateBranch(propagate_science!, science, science.graph)
    return algorithm_graph((
        algorithm_node(:pyramid_rate, RateBranch, wfs),
        algorithm_node(:science_rate, RateBranch, camera),
    ))
end

# The two adapter types distinguish the native and Proper prescriptions.
# Their grids vary with resolution and their other settings are fixed here.
function AlgorithmGraphs.graph_node_cost_key(::Type{RateBranch}, owner)
    inputs = map(name -> size(graph_input(owner.graph, name)), keys(owner.graph.inputs))
    return (; inputs, outputs=map(size, owner.graph.outputs),
        diameter=DIAMETER, wavelength=WAVELENGTH, irradiance=IRRADIANCE)
end

function prepare_optics(opd, path; trace_frames=0, science_opd=opd)
    pyramid = prepare_pyramid(opd; trace_frames)
    telescope = Telescope(; resolution=size(opd, 1), diameter=DIAMETER, T=Float32,
        backend=backend(science_opd))
    pupil = PupilFunction(telescope, science_opd)
    synchronize_product!(science_opd)
    return pyramid, prepare_science(pupil, Val(path); trace_frames)
end

function rate_workload(resolution, path)
    FFTW.get_num_threads() == BLAS.get_num_threads() == 1 ||
        throw(ArgumentError("build the reference rates with one FFTW and BLAS thread"))
    opd = Float32[1e-7 * (2i - resolution - 1) / resolution
        for i in 1:resolution, j in 1:resolution]
    factory() = rate_definition(prepare_optics(copy(opd), path)...)
    pyramid, science = prepare_optics(copy(opd), path)
    step_graph!(pyramid)
    propagate_science!(science)
    return factory, (; wfs=copy(graph_output(pyramid, :rate)), image=copy(science.rate))
end

function rate_products(graph)
    pyramid = AlgorithmGraphs.prepared_graph_node(graph, :pyramid_rate)
    science = AlgorithmGraphs.prepared_graph_node(graph, :science_rate)
    return (; wfs=graph_output(pyramid.graph, :rate), image=science.branch.rate)
end

"""Compare CPU budgets on the two optical rates for a fixed, tilted pupil."""
function tune_rate_budget(candidates; resolution, path=:native, max_cores, max_graph_bytes)
    all(b -> b.workers <= 2, candidates) ||
        throw(ArgumentError("the rate graph has only two independent branches"))
    factory, expected = rate_workload(resolution, path)
    function verify(graph, b)
        actual = rate_products(graph)
        b.fftw_threads == b.blas_threads == 1 && return actual == expected
        return isapprox(actual.wfs, expected.wfs; rtol=64eps(Float32)) &&
            isapprox(actual.image, expected.image; rtol=64eps(Float32))
    end
    return AlgorithmGraphs.tune_graph_cpu(factory, factory(), candidates;
        max_cores, max_graph_bytes, verify)
end

function prepare_rates(pyramid, science, workers, scheduling, path, resolution, cached, budget;
        trace_frames=0)
    isnothing(budget) ||
        return prepare_algorithm_graph(rate_definition(pyramid, science); execution=budget, trace_frames)
    workers == 1 && return nothing
    definition = rate_definition(pyramid, science)
    profile = if scheduling === :ranked
        AlgorithmGraphs.profile_graph_costs(definition; workers, cached) do
            rate_definition(prepare_optics(zeros(Float32, resolution, resolution), path)...)
        end
    end
    execution = ThreadedGraphExecution(workers; scheduling, profile)
    return prepare_algorithm_graph(definition; execution, trace_frames)
end

# Placement is explicit and fixed until the plant is rebuilt. The controller,
# command clock, atmosphere, mirror and WFS never move between owners.
struct RatePlacement
    host_science::Bool
    overlap::Bool
    field_event::Bool
    max_cut_bytes::Int
    function RatePlacement(; host_science=false, overlap=false, field_event=false,
            max_cut_bytes=0)
        field_event && (!overlap || host_science) &&
            throw(ArgumentError("field events require two overlapping device branches"))
        max_cut_bytes >= 0 || throw(ArgumentError("negative cut storage limit"))
        return new(host_science, overlap, field_event, max_cut_bytes)
    end
end

function check_placement(placement, target, n)
    if placement.host_science || placement.overlap
        target == Backends.HostComputeDevice() &&
            throw(ArgumentError("rate placement requires an accelerator plant"))
    end
    if placement.host_science
        bytes = Base.Checked.checked_mul(Base.Checked.checked_mul(n, n), sizeof(Float32))
        bytes <= placement.max_cut_bytes ||
            throw(ArgumentError("the pupil transfer exceeds the cut storage limit"))
    end
    return nothing
end

function prepare_plant(t, seed, path, target=Backends.HostComputeDevice(),
        resolution=DEFAULT_RESOLUTION, branch_workers=1, branch_scheduling=:levels,
        cached=nothing, branch_budget=nothing; trace_frames=0, placement=RatePlacement())
    if !isnothing(branch_budget)
        branch_workers == 1 && branch_scheduling === :levels ||
            throw(ArgumentError("the measured budget already determines branch scheduling"))
        target == Backends.HostComputeDevice() ||
            throw(ArgumentError("a branch budget requires a CPU plant"))
    end
    branch_workers in (1, 2) || throw(ArgumentError("use one or two optical workers"))
    branch_workers == 1 && branch_scheduling !== :levels &&
        throw(ArgumentError("select two optical workers to change branch scheduling"))
    branch_workers == 1 || target == Backends.HostComputeDevice() ||
        throw(ArgumentError("parallel optical branches require a CPU plant"))
    resolution >= 8 && iseven(resolution) ||
        throw(ArgumentError("the two-sample Pyramid needs an even resolution of at least 8"))
    check_placement(placement, target, resolution)
    placement.field_event && path !== :native &&
        throw(ArgumentError("only native science has a separate field formation step"))
    air = prepare_atmosphere(t, seed, target, resolution; trace_frames)
    mirror = prepare_mirror(target, resolution; trace_frames)
    composition = prepare_pupil(air, mirror, target, resolution; trace_frames)
    opd = graph_output(composition, Val(:opd))
    # A rate graph already times both optical jobs. Keep its nested owner
    # types identical to those used by the cost profile and CPU search.
    nested = branch_workers > 1 || !isnothing(branch_budget)
    science_opd = placement.host_science ? zeros(Float32, size(opd)) : opd
    pyramid, science = prepare_optics(opd, path; science_opd,
        trace_frames=nested ? 0 : trace_frames)
    handoff = placement.field_event ?
        StreamHandoff(pyramid.context, science.graph.context) : nothing
    field_submit = isnothing(handoff) ? nothing :
        FieldSubmission(science, handoff, ModelTimestamp(0))
    field_wait = isnothing(handoff) ? nothing : WaitForField(handoff)
    rates = prepare_rates(pyramid, science, branch_workers, branch_scheduling,
        path, resolution, cached, branch_budget; trace_frames)
    wfs_rate = graph_output(pyramid, Val(:rate))
    # The CCD requires angular metadata. The illustrative WFS plate scale
    # does not rescale the cell-integrated Pyramid photon rate.
    wfs = prepare_exposure(wfs_rate, schedule_period(t.wfs), 0.1; trace_frames)
    camera = prepare_exposure(science.rate, t.science_exposure,
        rad2deg(WAVELENGTH / DIAMETER) * 3600; trace_frames)
    staging = target == Backends.HostComputeDevice() ? nothing : zeros(Float32, size(wfs_rate))
    return (; target, resolution, air, mirror, composition, pyramid, wfs_rate, science, rates,
        wfs, camera, staging, branch_budget, trace_frames, placement, handoff, field_submit, field_wait)
end
