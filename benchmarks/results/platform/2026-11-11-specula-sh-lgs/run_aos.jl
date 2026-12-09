using AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.WavefrontSensors
using AdaptiveOpticsSim.Backends, LinearAlgebra, TOML

device, output = ARGS
if device == "cuda"
    import CUDA
    @assert CUDA.functional()
    CUDA.allowscalar(false)
end
backend = device == "cuda" ? CUDABackend() : CPUBackend()
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
config = TOML.parsefile(joinpath(@__DIR__, "cases.toml"))
diameter = config["diameter_m"]
wavelength_m = config["wavelength_m"]
n = config["lenslets"]
for name in ("baseline", "single", "multilayer", "wide", "wide_large_period")
    case = config[name]
    tel = Telescope(; resolution=case["resolution"], diameter, backend)
    pupil = PupilFunction(tel)
    fill!(pupil.amplitude, 1.0)
    sensor = ShackHartmannWFS(tel; n_lenslets=n, n_pix_subap=config["pixels"],
        threshold=0.0, threshold_convolution=0.0)
    source = if haskey(case, "altitudes")
        LGSSource(; wavelength=wavelength_m, photon_irradiance=1.0,
            fwhm_spot_up=case["fwhm"], laser_launch_xy_m=Tuple(case["launch"]),
            sodium_layer_profile=SodiumLayerProfile(case["altitudes"], case["weights"]))
    else
        Source(band=:custom, wavelength=wavelength_m, photon_irradiance=1.0)
    end
    rate = shack_hartmann_rate_map(sensor, pupil, source)
    plan = prepare_wfs_optics(shack_hartmann_optics(sensor, source), pupil, rate)
    form_wfs_optical_products!(rate, pupil, plan)
    @assert compute_device(rate.values) == compute_device(pupil.opd)
    @assert all(sensor.front_end.layout.valid_mask_host)
    @assert plan.workspace.effective_padding == 2
    write(joinpath(output, "aos-$device-$name.frame"), Array(rate.values))
    if haskey(case, "altitudes")
        write(joinpath(output, "aos-$device-$name.spectrum"), Array(plan.workspace.lgs_kernel_fft))
    end
end
