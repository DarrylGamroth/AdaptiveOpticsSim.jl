using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Optics
using BenchmarkTools, LinearAlgebra, Random, Statistics, SHA
BLAS.set_num_threads(1)
AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
function report(f, label)
    f()
    trial = @benchmark $f() samples=240 evals=1 seconds=5
    println(label, " median_us=", median(trial).time / 1000, " samples=", length(trial.times),
            " bytes=", trial.memory, " allocs=", trial.allocs)
end
digest(a) = bytes2hex(sha256(reinterpret(UInt8, vec(a))))
function run(T)
    rng = Xoshiro(37)
    pupil = PupilFunction(Telescope(resolution=128, diameter=T(6), T=T); T=T)
    src = Source(band=:custom, wavelength=T(800e-9), photon_irradiance=T(2), T=T)
    pupil.opd .= T(1e-7) .* randn(rng, T, size(pupil.opd))
    stage = prepare_direct_imaging(pupil, src; zero_padding=2)
    report(() -> form_direct_image!(stage), "direct $T")
    for scale in (T(1), T(0.5), T(-2))
        pupil.opd .*= scale
        form_direct_image!(stage)
        println("direct_digest $T ", digest(stage.field.values), " ", digest(stage.output.values))
    end
    n = 512
    rates = rand(rng, T, n,n) .* 1000
    node = ccd_detector_acquisition_node(:camera; rows=n, columns=n,
        pixel_scale_arcsec=1, wavelength_m=800e-9, exposure_duration_s=0.01,
        quantum_efficiency=0.73, rng_seed=41, photon_noise=false, readout_noise=false,
        photon_rate_schema="detector.rate/1", frame_schema="detector.frame/1", T)
    graph = prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:rate, :camera=>:photon_rate, rates),),
        outputs=(graph_output(:frame, :camera=>:frame),)))
    report(() -> step_graph!(graph), "ccd $T")
    for factor in (T(1), T(0.5), T(2))
        graph_input(graph,:rate) .*= factor
        step_graph!(graph)
        println("ccd_digest $T ", digest(graph_output(graph,:frame)))
    end
end
for T in (Float32,Float64)
    run(T)
end
