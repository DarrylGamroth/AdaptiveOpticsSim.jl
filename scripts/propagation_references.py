"""External propagation checks for AOS. See test/reference_propagation/README.md."""
import json
from pathlib import Path
import subprocess
import sys

import hcipy as hp
import numpy as np
from scipy.ndimage import map_coordinates
import specula

specula.init(-1, precision=0)
from specula.data_objects.simul_params import SimulParams
from specula.data_objects.source import Source
from specula.lib.calc_psf import calc_psf_from_ef
from specula.processing_objects.atmo_propagation import (
    AtmoPropagation, angular_spectrum_propagation, fraunhofer_far_field_propagation,
)

dx, wavelength = 0.003, 800e-9


def hcipy_drift(u, z, padding=1, oversampling=1, *, dx=dx, wavelength=wavelength):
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


def atmosphere(n, *, dx=dx, wavelength=wavelength):
    sim = SimulParams(pixel_pupil=n, pixel_pitch=dx)
    nm = wavelength * 1e9
    star = Source([0, 0], 0, wavelengthInNm=nm)
    return AtmoPropagation(sim, {"star": star}, doFresnel=True, wavelengthInNm=nm,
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


def write_plane(lines, name, data):
    # One vector per Julia column.
    lines.append(f"{name} = [")
    lines.extend("  " + json.dumps(col.tolist(), allow_nan=False) + "," for col in data.T)
    lines.append("]")


def layered_reference(lines):
    # Altitudes are deliberately out of propagation order. Each phase screen
    # is in radians at the reference wavelength before turbulence weighting.
    n, pitch, dt, reference = 16, 0.02, 0.001, 500e-9
    altitude = [0, 3500, 1250]
    fraction = [0.2, 0.5, 0.3]
    speed = [4, 11, 7]
    direction = [90, 0, 180]
    separation, angle = 3.2, -32
    wavelengths, weights = [675e-9, 925e-9], [0.3, 0.7]
    config = dict(n=n, pitch_m=pitch, step_s=dt, reference_m=reference, altitude_m=altitude,
                  fraction=fraction, speed_m_s=speed, direction_deg=direction,
                  separation_arcsec=separation, angle_deg=angle,
                  wavelengths_m=wavelengths, weights=weights)
    lines.extend(["", "[layered]"])
    lines.extend(f"{key} = {json.dumps(value)}" for key, value in config.items())

    def unit(degrees):
        theta = np.deg2rad(degrees)
        return np.array([np.cos(theta), np.sin(theta)])

    x, y = np.indices((3*n, 3*n)) - n
    # A ground piston puts the physical OPD one full turn beyond the
    # principal phase. A matching complex field alone cannot detect a lost turn.
    screens = [20 + 0.8*np.sin(0.43*x + 0.11*y), 1.2*np.cos(0.29*x - 0.53*y + 0.4),
               0.9*np.sin(0.18*x + 0.47*y + 0.03*x*y)]
    rays = np.indices((n, n)) + n
    sky = np.deg2rad(separation / 3600) * unit(angle)
    for wavelength_m in wavelengths:
        sampling = dict(dx=pitch, wavelength=wavelength_m)
        model = atmosphere(n, **sampling)
        for step in (1, 2):
            h = s = np.ones((n, n), dtype=complex)
            geometric_phase = np.zeros((n, n))
            for k, lower in ((1, 2), (2, 0), (0, None)):
                wind = speed[k] * unit(direction[k])
                offset = (altitude[k]*sky - step*dt*wind) / pitch
                phase = map_coordinates(screens[k], rays + offset[:, None, None], order=1)
                phase *= np.sqrt(fraction[k]) * reference / wavelength_m
                geometric_phase += phase
                phasor = np.exp(1j * phase)
                h, s = h*phasor, s*phasor
                if lower is not None:
                    distance = altitude[k] - altitude[lower]
                    h = hcipy_drift(h, distance, **sampling)
                    s = specula_drift(model, s, distance)
                    np.testing.assert_allclose(s, h, rtol=2e-12, atol=2e-14)
            np.testing.assert_allclose(np.sum(abs(h)**2), n*n, rtol=2e-12)
            np.testing.assert_equal(np.rint((geometric_phase - np.angle(h)) / (2*np.pi)), 1)
            lines.extend(["", "[[layered.frames]]", f"wavelength_m = {wavelength_m}",
                          f"step = {step}"])
            write_plane(lines, "real", h.real)
            write_plane(lines, "imag", h.imag)


def generate(path):
    hcipy = checked_revision(hp, "a4f6ce55d49a2d58d9e7235edddaea9b7a20cb7c")
    spec = checked_revision(specula, "d36e8d20eb541b5d32341baba696fb295116b399")
    z = 45.0  # Below the Fresnel sampling limit on both grids.
    lines = [f'hcipy = "{hcipy}"', f'specula = "{spec}"', f"pitch_m = {dx}",
             f"wavelength_m = {wavelength}", f"distance_m = {z}"]
    for n in (7, 8):
        lines.extend(["", "[[cases]]", f"n = {n}"])
        for name, data in reference_case(n, z).items():
            write_plane(lines, name, data)
    layered_reference(lines)
    path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
