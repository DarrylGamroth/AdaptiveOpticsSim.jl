# Phase 5.4 paired graph replay. See README.md for the two-core protocol.
include("readiness.jl")
const SCHEDULES = (:ready, :ranked)

# Four independent 128² WFS branches compete with a fifth, potentially
# larger, sensor that needs a short pupil OPD composition first.
function sensor_graph(n, compose_first)
    m = Multirate
    air = Float32[1e-7 * (2i - n - 1) / n for i in 1:n, j in 1:n]
    mirror = Float32[-2e-7 * (2j - n - 1) / n for i in 1:n, j in 1:n]
    combine = pupil_opd_composition_node(:compose; resolution=n,
        uncompensated_opd_schema=m.OPD_SCHEMA, surface_opd_schema=m.OPD_SCHEMA,
        pupil_opd_schema=m.OPD_SCHEMA)
    sensor(name, resolution) = pyramid_rate_node(name; resolution,
        telescope_diameter_m=m.DIAMETER, pupil_samples=2, modulation=0,
        diffraction_padding=2, source_wavelength_m=m.WAVELENGTH,
        source_photon_irradiance_m2_s=m.IRRADIANCE, opd_schema=m.OPD_SCHEMA,
        photon_rate_schema=m.RATE_SCHEMA)
    names = (:wfs1, :wfs2, :wfs3, :wfs4)
    direct = map(name -> sensor(name, 128), names)
    inputs = ntuple(4) do i
        tilt = Float32[1e-7 * i * (2j - 129) / 128 for k in 1:128, j in 1:128]
        graph_input(names[i], names[i] => :opd, tilt)
    end
    outputs = map(name -> graph_output(name, name => :photon_rate), names)
    roots = compose_first ? (combine, direct...) : (direct..., combine)
    return algorithm_graph((roots..., sensor(:residual, n));
        inputs=(inputs..., graph_input(:air, :compose => :uncompensated_opd, air),
            graph_input(:mirror, :compose => :surface_opd, mirror)),
        links=(link(:compose => :pupil_opd, :residual => :opd),),
        outputs=(outputs..., graph_output(:opd, :compose => :pupil_opd),
            graph_output(:residual, :residual => :photon_rate)))
end

function serial_products(definition)
    serial = prepare_algorithm_graph(definition)
    step_graph!(serial)
    expected = map(copy, serial.outputs)
    @assert expected.opd == graph_input(serial, :air) .+ graph_input(serial, :mirror)
    @assert all(x -> all(isfinite, x), expected)
    @assert expected.wfs1 != expected.wfs4
    return expected
end

function prepare_pair(definition, profile)
    return map(SCHEDULES) do scheduling
        execution = ThreadedGraphExecution(2; scheduling,
            profile=scheduling === :ranked ? profile : nothing)
        prepare_algorithm_graph(definition; execution)
    end
end

function record_setup(io, name, n, factory, definition, profile)
    # Warm both the fresh-profile and cache-hit paths before measuring them.
    costs = AlgorithmGraphs.profile_graph_costs
    @assert costs(factory, definition; cached=profile) === profile
    for round in 1:5
        fresh = @timed costs(factory, definition)
        hit = @timed costs(factory, definition; cached=profile)
        @assert hit.value === profile
        for (label, data) in ((:profile, fresh), (:reuse, hit))
            println(io, join((name, n, round, label, data.time * 1e3, data.bytes, ""), ','))
        end
        for i in (isodd(round) ? (1, 2) : (2, 1))
            scheduling = SCHEDULES[i]
            execution = ThreadedGraphExecution(2; scheduling,
                profile=i == 1 ? nothing : profile)
            data = @timed prepare_algorithm_graph(definition; execution)
            println(io, join((name, n, round, scheduling, data.time * 1e3, data.bytes, ""), ','))
        end
    end
end

function compare_sensors(io, setup, n, compose_first, block_size)
    name = compose_first ? :compose_first : :sensors_first
    factory = () -> sensor_graph(n, compose_first)
    definition = factory()
    expected = serial_products(definition)
    profile = AlgorithmGraphs.profile_graph_costs(factory, definition)
    runs = prepare_pair(definition, profile)
    ranks = first(last(runs).execution.schedule).schedule.queue.ranks
    for (i, (node, ns)) in enumerate(pairs(profile.node_ns))
        println(setup, join((name, n, 0, node, Float64(ns) / 1e6, "", Int(ranks[i])), ','))
    end
    record_setup(setup, name, n, factory, definition, profile)
    measure_schedules(io, name, n, runs, expected; block_size, schedules=SCHEDULES)
end

function compare_ranked_loop(io)
    expected = trace!(prepare_simulation(resolution=128))
    runs = map(SCHEDULES) do branch_scheduling
        sim = prepare_simulation(; resolution=128, branch_workers=2, branch_scheduling)
        validate!(sim, expected, true)
        sim
    end
    measure_schedules(io, :closed_loop, 128, runs, expected; schedules=SCHEDULES)
end

function benchmark_ranked(io, setup; blocks=false)
    Threads.nthreads(:default) == 2 || error("run with --threads=2,0")
    Backends.configure_fftw_threading!(:default)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        budget!(1, 1)
        println(io, "case,width,round,order,scheduling,ms,bytes,gc_ms,reset_ms,reset_bytes")
        println(setup, "case,width,round,operation,ms,bytes,rank_ns")
        for (n, first) in ((256, false), (256, true), (128, false))
            compare_sensors(io, setup, n, first, blocks ? 10 : 1)
            flush(setup)
        end
        blocks || compare_ranked_loop(io)
    finally
        budget!(fft, blas)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) &&
    benchmark_ranked(stdout, stderr; blocks="--blocks" in ARGS)
