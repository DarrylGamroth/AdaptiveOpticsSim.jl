"""Compare propagation.jl outputs with CPU double-precision reference libraries."""
import csv
from pathlib import Path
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
directory = Path(sys.argv[1])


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


def specula_focus(model, u):
    # The full SPECULA far-field step includes quadratic Fresnel factors.
    # Isolate its DFT matrix at the distance where its two pitches agree.
    n = len(u)
    z = n * dx**2 / (model.wavelengthInNm * 1e-9)
    (_, _, dft), _, _ = model.fraunhofer_propagator(z)
    # SPECULA's matrix uses j - floor(N/2) + 1/2. On odd grids its coordinates
    # exceed AOS's by 1/2. Translate both matrix axes, including the cross term.
    s = np.arange(n) - (n - 1) / 2
    delta = (n % 2) / 2
    ramp = np.exp(2j * np.pi * delta * (s[:, None] + s + delta) / n)
    return ramp * (dft @ (ramp * u) @ dft.T) / n


def specula_image(u):
    # calc_psf_from_ef shifts DC to floor(N/2). On even grids evaluate the
    # Fourier sum half a bin higher on both axes to match AOS coordinates.
    n = len(u)
    j = np.arange(n)
    delta = n // 2 - (n - 1) / 2
    ramp = np.exp(-2j * np.pi * delta * (j[:, None] + j) / n)
    return calc_psf_from_ef(u * ramp, normalize=False) / n**2


def relative(actual, reference):
    return np.linalg.norm(actual - reference) / np.linalg.norm(reference)


def flux(x):
    return np.sum(abs(x)**2) if np.iscomplexobj(x) else np.sum(x)


def compare(n, precision, writer):
    def read(backend, name):
        if name == 'image':
            dtype = np.float32 if precision == 'Float32' else np.float64
        else:
            dtype = np.complex64 if precision == 'Float32' else np.complex128
        values = np.fromfile(directory / f'{backend}-{precision}-{n}-{name}.bin', dtype)
        return values.reshape((n, n), order='F').astype(np.float64 if name == 'image' else np.complex128)

    u = read('cpu', 'input')
    assert np.array_equal(u, read('cuda', 'input'))
    z1, z2, z3 = np.array([745, 5001.0002, -320]) * (n / 480)
    model = atmosphere(n)
    relay_h = hcipy_drift(hcipy_drift(u, z1), z2)
    relay_s = specula_drift(model, specula_drift(model, u, z1), z2)
    references = {
        'HCIPy': (relay_h, hcipy_focus(relay_h), abs(hcipy_focus(hcipy_drift(relay_h, z3)))**2),
        'SPECULA': (relay_s, specula_focus(model, relay_s), specula_image(specula_drift(model, relay_s, z3))),
    }
    # Include an isolated single-stage Fraunhofer check with identical inputs.
    for backend in ('cpu', 'cuda'):
        actual = [read(backend, name) for name in ('relay', 'focal', 'image')]
        for library, expected in references.items():
            isolated = hcipy_focus(actual[0]) if library == 'HCIPy' else specula_focus(model, actual[0])
            errors = [relative(x, y) for x, y in zip(actual, expected)]
            errors.append(relative(actual[1], isolated))
            errors.append(max(abs(flux(x) / flux(y) - 1) for x, y in zip(actual, expected)))
            errors.append(max(abs(flux(x) / flux(u) - 1) for x in actual))
            writer.writerow([n, precision, backend, library, *[f'{x:.9g}' for x in errors]])
            assert max(errors) < (3e-6 if precision == 'Float32' else 2e-12), errors


def gaussian_probe(n, writer):
    # The 900 m step exceeds N Δx² / λ for N=64 only. Compare each method
    # to the unbounded paraxial solution independently.
    z, radius = 900, 6 * dx
    x = (np.arange(n) - (n - 1) / 2) * dx
    r2 = (x[:, None]**2 + x**2) / radius**2
    beam = np.exp(-r2).astype(complex)
    q = 1 + 1j * wavelength * z / (np.pi * radius**2)
    expected = np.exp(-r2 / q) / q
    fields = {'HCIPy 1x1': hcipy_drift(beam, z),
              'HCIPy 2x1': hcipy_drift(beam, z, padding=2),
              'HCIPy 2x2': hcipy_drift(beam, z, padding=2, oversampling=2),
              'SPECULA': specula_drift(atmosphere(n), beam, z)}
    for backend in ('cpu', 'cuda'):
        data = np.fromfile(directory / f'{backend}-{n}-beam.bin', np.complex128)
        fields[backend] = data.reshape((n, n), order='F')
    for name, field in fields.items():
        writer.writerow([n, name, relative(field, expected),
                         relative(abs(field)**2, abs(expected)**2), abs(flux(field) / flux(beam) - 1)])


with (directory / 'propagation.csv').open('w', newline='') as stream:
    writer = csv.writer(stream, lineterminator='\n')
    writer.writerow(['n', 'samples', 'backend', 'reference', 'relay', 'focal', 'image',
                     'isolated_focus', 'flux_vs_reference', 'flux_vs_incident'])
    for n in (63, 64, 480):
        for precision in ('Float32', 'Float64'):
            compare(n, precision, writer)
with (directory / 'gaussian.csv').open('w', newline='') as stream:
    writer = csv.writer(stream, lineterminator='\n')
    writer.writerow(['n', 'method', 'field', 'intensity', 'flux_vs_incident'])
    for n in (64, 128):
        gaussian_probe(n, writer)
