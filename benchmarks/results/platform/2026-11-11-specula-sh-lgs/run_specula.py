import sys
import tomllib
from pathlib import Path

import numpy as np
import specula

device, directory = sys.argv[1:]
target = {"cpu": -1, "cuda": 0}[device]
specula.init(target, precision=0)

from specula import cpuArray
from specula.base_value import BaseValue
from specula.data_objects.electric_field import ElectricField
from specula.data_objects.laser_launch_telescope import LaserLaunchTelescope
from specula.data_objects.simul_params import SimulParams
from specula.processing_objects.sh import SH

config = tomllib.loads(Path(__file__).with_name("cases.toml").read_text())
diameter = config["diameter_m"]
wavelength = config["wavelength_m"]
n = config["lenslets"]
pixels = config["pixels"]
scale = 180 * 3600 / np.pi * wavelength / (diameter / n) / 2
options = dict(target_device_idx=target, precision=0)
for name in ("baseline", "single", "multilayer", "wide", "wide_large_period"):
    case = config[name]
    resolution = case["resolution"]
    pitch = diameter / resolution
    launch = None
    if "altitudes" in case:
        heights = np.array(case["altitudes"])
        weights = np.array(case["weights"])
        focus = weights.sum() / (weights / heights).sum()
        x, y = case["launch"]
        launch = LaserLaunchTelescope(simul_params=SimulParams(pixel_pupil=resolution, pixel_pitch=pitch),
                                      tel_position=[-y, x, 0.0],
                                      beacon_focus=focus, spot_size=case["fwhm"], **options)
        # Cancel SPECULA's inverse-square weight factor. Both models then
        # receive the declared photon-return fractions at the telescope.
        intensities = weights * (heights / focus) ** 2
    sh = SH(wavelengthInNm=wavelength * 1e9, subap_wanted_fov=pixels * scale,
            sensor_pxscale=scale, subap_on_diameter=n, subap_npx=pixels,
            fov_ovs_coeff=1.0, laser_launch_tel=launch, **options)
    ef = ElectricField(resolution, resolution, pitch, S0=1, **options)
    inputs = {"in_ef": ef}
    if launch is not None:
        inputs.update(sodium_altitude=BaseValue(value=ef.to_xp(heights), **options),
                      sodium_intensity=BaseValue(value=ef.to_xp(intensities), **options))
    for key, item in inputs.items():
        item.generation_time = 1
        sh.inputs[key].set(item)
    sh.setup()
    assert sh._fft_size == 2 * resolution // n
    assert np.isclose(sh._fov_resolution_arcsec, scale)
    sh.check_ready(1)
    sh.trigger()
    output = sh.outputs["out_i"].i
    assert (type(output).__module__.split(".")[0] == "cupy") == (device == "cuda")
    prefix = Path(directory) / f"specula-{device}-{name}"
    # G integrates in arcsec. Parseval gives period² times the squared
    # pupil amplitude summed over samples before conversion to photons/s.
    np.save(str(prefix) + ".physical.npy", cpuArray(output) * (pitch / sh._fft_period_arcsec) ** 2)
    sh.post_trigger()
    np.save(str(prefix) + ".frame.npy", cpuArray(output))
    if launch is not None:
        np.save(str(prefix) + ".spectrum.npy", cpuArray(sh._kernelobj.kernels))
