"""External propagation checks for AOS. See test/reference_propagation/README.md."""
import json
from pathlib import Path
import subprocess
import sys

import hcipy as hp
import numpy as np
import specula

specula.init(-1, precision=0)
from specula.data_objects.simul_params import SimulParams
from specula.data_objects.source import Source
from specula.lib.calc_psf import calc_psf_from_ef
from specula.processing_objects.atmo_propagation import (
    AtmoPropagation, angular_spectrum_propagation, fraunhofer_far_field_propagation,
)

dx, wavelength = 0.003, 800e-9


def hcipy_drift(u, z, padding=1, oversampling=1):
    grid = hp.make_pupil_grid(len(u), len(u) * dx)
    wave = hp.Wavefront(hp.Field((u / dx).ravel(), grid), wavelength)
    # Match the periodic AOS grid and its sampled transfer, without cell averaging.
    drift = hp.FresnelPropagator(grid, z, num_oversampling=oversampling, zero_padding=padding)
    phase = np.exp(1j * (2 * np.pi / wavelength) * z)
    return np.asarray(drift(wave).electric_field.shaped) * dx / phase


def hcipy_focus(u):
    n = len(u)
    grid = hp.make_pupil_grid(n, n * dx)
    wave = hp.Wavefront(hp.Field((u / dx).ravel(), grid), wavelength)
    pitch = wavelength / (n * dx)
    focal = hp.make_uniform_grid([n, n], n * pitch)
    lens = hp.FraunhoferPropagator(grid, focal, focal_length=1)
    # Convert field density to cell amplitudes and remove the lens factor 1/i.
    return np.asarray(lens(wave).electric_field.shaped) * (1j * pitch)


def atmosphere(n):
    sim = SimulParams(pixel_pupil=n, pixel_pitch=dx)
    star = Source([0, 0], 0, wavelengthInNm=800)
    return AtmoPropagation(sim, {"star": star}, doFresnel=True, wavelengthInNm=800,
                           mergeLayersContrib=False, padding_factor=1)


def specula_drift(model, u, z):
    plan, far = model.calc_propagators(z)
    out = u.copy()
    if far:
        fraunhofer_far_field_propagation(out, plan, model.ft_ef1)
    else:
        angular_spectrum_propagation(out, plan, model.ft_ef1, np)
    return out


def specula_image(u):
    # calc_psf_from_ef shifts DC to floor(N/2). On even grids evaluate the
    # Fourier sum half a bin higher on both axes to match AOS coordinates.
    n = len(u)
    j = np.arange(n)
    delta = n // 2 - (n - 1) / 2
    ramp = np.exp(-2j * np.pi * delta * (j[:, None] + j) / n)
    return calc_psf_from_ef(u * ramp, normalize=False) / n**2


def checked_revision(module, revision):
    root = Path(module.__file__).resolve().parents[1]

    def git(*args):
        return subprocess.check_output(["git", "-C", root, *args], text=True).strip()

    if git("rev-parse", "HEAD") != revision or git("status", "--porcelain"):
        raise RuntimeError(f"Use a clean {module.__name__} checkout at {revision}")
    return revision


def reference_case(n, z):
    # Offset apodization and unequal phase slopes distinguish the axes.
    x, y = np.indices((n, n)) - (n - 1) / 2
    u = np.exp(-((x - 0.6)**2 + 1.5 * (y + 0.3)**2) / 5 + 1j * (0.7 * x - 0.3 * y))
    model = atmosphere(n)
    drift = hcipy_drift(u, z)
    focus = hcipy_focus(u)
    other_drift = specula_drift(model, u, z)
    image = specula_image(u)
    # Compare libraries before writing. Never fit a scale, position or phase.
    np.testing.assert_allclose(other_drift, drift, rtol=2e-12, atol=2e-14)
    np.testing.assert_allclose(image, abs(focus)**2, rtol=2e-12, atol=2e-14)
    return {
        "input_real": u.real, "input_imag": u.imag,
        "hcipy_fresnel_real": drift.real, "hcipy_fresnel_imag": drift.imag,
        "specula_fresnel_real": other_drift.real, "specula_fresnel_imag": other_drift.imag,
        "hcipy_fraunhofer_real": focus.real, "hcipy_fraunhofer_imag": focus.imag,
        "specula_psf": image,
    }


def generate(path):
    hcipy = checked_revision(hp, "a4f6ce55d49a2d58d9e7235edddaea9b7a20cb7c")
    spec = checked_revision(specula, "d36e8d20eb541b5d32341baba696fb295116b399")
    z = 45.0  # Below the Fresnel sampling limit on both grids.
    lines = [f'hcipy = "{hcipy}"', f'specula = "{spec}"', f"pitch_m = {dx}",
             f"wavelength_m = {wavelength}", f"distance_m = {z}"]
    for n in (7, 8):
        lines.extend(["", "[[cases]]", f"n = {n}"])
        for name, data in reference_case(n, z).items():
            # Store columns explicitly so Julia can reconstruct the matrix with hcat.
            lines.append(f"{name} = [")
            lines.extend("  " + json.dumps(col.tolist(), allow_nan=False) + ","
                         for col in data.T)
            lines.append("]")
    path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
