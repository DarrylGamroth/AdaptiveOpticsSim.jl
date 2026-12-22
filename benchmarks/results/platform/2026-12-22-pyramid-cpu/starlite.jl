# Run against the same adaptive-optics-simulations checkout for both revisions.
using Serialization
include(joinpath(abspath(ARGS[1]), "tools/scao/reconstruction/model.jl"))

function measure(optics, residuals, path, mode)
    frames = [copy(exposure!(optics, opd)) for opd in residuals]
    mode == "record" && serialize(path, frames)
    references = deserialize(path)
    for (opd, expected) in zip(residuals, references)
        fill!(optics.camera.rate.values, NaN32)
        frame = exposure!(optics, opd)
        error = norm(frame - expected) / norm(expected)
        flux = abs(sum(Float64, frame) / sum(Float64, expected) - 1)
        @show error flux
        @assert error < 3e-6 && flux < 3e-6
    end
    bytes = @allocated exposure!(optics, first(residuals))
    GC.gc()
    samples = [1e3 * @elapsed(exposure!(optics, opd)) for _ in 1:5 for opd in residuals]
    @show bytes extrema(samples) median(samples)
end

function run_case(root, path, mode)
    @assert mode in ("record", "compare")
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    c = experiment_case(joinpath(root, "starlite-elt-scao/simulation/spectra.yaml"))
    optics = prepare_camera(c, B.CPUBackend(), Array)
    state = SCAO.atmosphere(c.tel, c.spec["atmosphere"], 92102)
    surface = SCAO.fit_surface!(c.m, SCAO.snapshot!(state, 0.010, c.w))
    residuals = [Float32.(SCAO.snapshot!(state, 0.012 + k * 0.0001, c.w) - surface)
        for k in 0:2]
    measure(optics, residuals, path, mode)
end

run_case(ARGS...)
