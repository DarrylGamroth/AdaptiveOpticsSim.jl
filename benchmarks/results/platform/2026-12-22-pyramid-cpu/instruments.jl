# REVOLT Copper production graph and the S711 optical sensor in isolation.
using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, YAML
using AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
using LinearAlgebra, Serialization, Statistics

function flat_frame!(b)
    sequence = step_hil_frame!(b)
    adopt_hil_command!(b, sequence)
    return sequence
end

function check_rate(rate, path, mode)
    @assert all(isfinite, rate) && norm(rate) > 0
    mode == "record" && serialize(path, rate)
    reference = deserialize(path)
    error = norm(rate - reference) / norm(reference)
    flux = abs(sum(Float64, rate) / sum(Float64, reference) - 1)
    @show error flux
    @assert error < 3e-6 && flux < 3e-6
end

function measure(system, path, mode)
    b = system.boundary
    for _ in 1:7
        flat_frame!(b)
    end
    check_rate(graph_output(system.graph, :pwfs_photon_rate), path, mode)
    bytes = @allocated flat_frame!(b)
    GC.gc()
    samples = [1e3 * @elapsed(flat_frame!(b)) for _ in 1:15]
    @show bytes extrema(samples) median(samples)
    @assert !graph_failed(system.graph)
end

# The mirror description exceeds the PipeWireAORTC 0.10.0 reader limit.
# Exercise the specified annulus, modulation and detector sampling directly.
function annular_camera(root)
    instrument = YAML.load_file(joinpath(root, "instrument.yaml"))
    definition = YAML.load_file(joinpath(root, "simulation/definition.yaml"))
    tel = instrument["telescope"]
    sensor = instrument["wavefront_sensors"]["pwfs"]
    guide = definition["sources"]["guide"]
    defaults = definition["defaults"]
    n = defaults["pupil_resolution"]
    telescope = Telescope(; resolution=n, diameter=tel["telescope_diameter_m"],
        central_obstruction=tel["central_obstruction_ratio"],
        pupil_reflectivity=tel["pupil_reflectivity"], T=Float32)
    source = Source(; band=Symbol(guide["source_band"]), magnitude=guide["source_magnitude"],
        wavelength=guide["source_wavelength_m"], T=Float32)
    wfs = PyramidWFS(telescope; pupil_samples=only(unique(sensor["pupil_shape"])),
        n_pix_separation=only(unique(sensor["pupil_separation_pixels"])),
        n_pix_edge=only(unique(sensor["pupil_edge_pixels"])),
        modulation=definition["components"]["pwfs"]["config"]["modulation"],
        modulation_points=defaults["modulation_points"], T=Float32)
    optics = PyramidOpticalFrontEnd(wfs, source)
    pupil = PupilFunction(telescope)
    opd_map(pupil) .= [1f-7 * sinpi((i - 2j) / n) for i in 1:n, j in 1:n]
    rate = photon_rate_map(optics, pupil)
    @assert size(rate.values) == Tuple(sensor["detector_shape"])
    return (; rate, pupil, prepared=prepare_wfs_optics(optics, pupil, rate))
end

expose!(c) = form_wfs_optical_products!(c.rate, c.pupil, c.prepared)

function measure_camera(c, path, mode)
    expose!(c)
    check_rate(c.rate.values, path, mode)
    bytes = @allocated expose!(c)
    GC.gc()
    samples = [1e3 * @elapsed(expose!(c)) for _ in 1:15]
    @show bytes extrema(samples) median(samples)
end

BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
root, directory, mode = ARGS
@assert mode in ("record", "compare")
println("REVOLT Copper production")
file = joinpath(root, "revolt-copper/simulation/definition.yaml")
system = PipeWireAORTC.InstrumentConfiguration.prepare_system(file;
    target=Backends.compute_device(zeros(Float32, 1)), execution=StreamGraphExecution(),
    simulation_graph="production", settings=Dict{String,Int}())
measure(system, joinpath(directory, "revolt-copper"), mode)
println("S711 camera")
measure_camera(annular_camera(joinpath(root, "s711")), joinpath(directory, "s711"), mode)
