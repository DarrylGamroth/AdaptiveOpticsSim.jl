# Compare both CPU schedules on identical prepared AOS operators. Startup
# and validation stay outside the timed interval. See the integration README.
include("branches.jl")

function two_pyramids(n, direct_first)
    m = Multirate
    air = Float32[1e-7 * (2i - n - 1) / n for i in 1:n, j in 1:n]
    mirror = Float32[-2e-7 * (2j - n - 1) / n for i in 1:n, j in 1:n]
    combine = pupil_opd_composition_node(:compose; resolution=n,
        uncompensated_opd_schema=m.OPD_SCHEMA, surface_opd_schema=m.OPD_SCHEMA,
        pupil_opd_schema=m.OPD_SCHEMA)
    sensor(name) = pyramid_rate_node(name; resolution=n, telescope_diameter_m=m.DIAMETER,
        pupil_samples=2, modulation=0, diffraction_padding=2,
        source_wavelength_m=m.WAVELENGTH, source_photon_irradiance_m2_s=m.IRRADIANCE,
        opd_schema=m.OPD_SCHEMA, photon_rate_schema=m.RATE_SCHEMA)
    direct = sensor(:direct)
    roots = direct_first ? (direct, combine) : (combine, direct)
    definition = algorithm_graph((roots..., sensor(:residual));
        inputs=(graph_input(:air, :compose => :uncompensated_opd, air),
            graph_input(:mirror, :compose => :surface_opd, mirror),
            graph_input(:direct, :direct => :opd, air)),
        links=(link(:compose => :pupil_opd, :residual => :opd),),
        outputs=(graph_output(:opd, :compose => :pupil_opd),
            graph_output(:direct, :direct => :photon_rate),
            graph_output(:residual, :residual => :photon_rate)))
    serial = prepare_algorithm_graph(definition)
    step_graph!(serial)
    expected = (; opd=air .+ mirror, direct=copy(graph_output(serial, :direct)),
        residual=copy(graph_output(serial, :residual)))
    @assert expected.opd == graph_output(serial, :opd)
    @assert expected.direct != expected.residual
    @assert all(isfinite, expected.direct) && all(isfinite, expected.residual)
    return definition, expected
end

function ready_trial!(graph::PreparedAlgorithmGraph, expected)
    for output in values(graph.outputs)
        fill!(output, NaN32)
    end
    previous = graph_step_sequence(graph)
    data = @timed step_graph!(graph)
    @assert graph_step_sequence(graph) == previous + 1
    @assert graph.outputs == expected
    return (data.time * 1e3, data.bytes, data.gctime * 1e3, 0.0, 0)
end

function ready_trial!(sim, expected)
    return trial!(sim, expected, true)
end

function measure_schedules(io, name, n, runs, reference; block_size=1,
        schedules=(:levels, :ready))
    for run in runs
        for _ in 1:5
            ready_trial!(run, reference)
        end
    end
    for (block, rounds) in enumerate(Iterators.partition(1:200, block_size))
        for (order, i) in enumerate(isodd(block) ? (1, 2) : (2, 1))
            schedule = schedules[i]
            for round in rounds
                data = ready_trial!(runs[i], reference)
                println(io, join((name, n, round, order, schedule, data...), ','))
            end
        end
    end
    flush(io)
end

function compare_pyramids(io, n, direct_first, block_size)
    definition, reference = two_pyramids(n, direct_first)
    runs = map((:levels, :ready)) do scheduling
        prepare_algorithm_graph(definition; execution=ThreadedGraphExecution(2; scheduling))
    end
    name = direct_first ? :direct_first : :compose_first
    measure_schedules(io, name, n, runs, reference; block_size)
end

function compare_loop(io, n)
    expected = trace!(prepare_simulation(; resolution=n))
    runs = map((:levels, :ready)) do branch_scheduling
        sim = prepare_simulation(; resolution=n, branch_workers=2, branch_scheduling)
        validate!(sim, expected, true)
        sim
    end
    measure_schedules(io, :closed_loop, n, runs, expected)
end

function benchmark_readiness(io; blocks=false)
    Threads.nthreads(:default) == 2 || error("run this comparison with --threads=2,0")
    Backends.configure_fftw_threading!(:default)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        budget!(1, 1)
        println(io, "case,width,round,order,scheduling,ms,bytes,gc_ms,reset_ms,reset_bytes")
        for n in (128, 256), direct_first in (false, true)
            compare_pyramids(io, n, direct_first, blocks ? 10 : 1)
        end
        blocks || compare_loop(io, 128)
    finally
        budget!(fft, blas)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) &&
    benchmark_readiness(stdout; blocks="--blocks" in ARGS)
