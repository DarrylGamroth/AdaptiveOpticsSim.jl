"""Independent monochromatic CAL2 reference using HCIPy (MIT, Por et al.).

Run after test/cal2_hcipy.jl. Read the instrument prescription and native GPI
arrays, never AOS propagation metadata, masks, fitted gains or output phases.
"""
import argparse
from pathlib import Path

import hcipy as hp
import numpy as np
import yaml


def grid(n, pitch):
    # PROPER places the origin on sample n/2, even on even grids.
    return hp.make_uniform_grid((n, n), n * pitch, has_center=True)


def disk(n, radius):
    """Pixel-averaged amplitude of a hard disk, radius in pixels."""
    x = np.arange(n) - n // 2
    r = np.hypot(x[:, None], x)
    mask = (r < radius).astype(float)
    rows, cols = np.nonzero(abs(r - radius) < 1)
    # Apply the edge allowance to squared distance on the 11 x 11 subcell grid.
    offsets = np.arange(-5, 6) / 11
    dx2 = (x[cols, None] + offsets) ** 2
    dy2 = (x[rows, None] + offsets) ** 2
    mask[rows, cols] = (dx2[:, :, None] + dy2[:, None, :] <=
                        radius**2 * (1 + 1e-10)).mean(axis=(1, 2))
    return mask


class Relay:
    """Paraxial ABCD reference with HCIPy propagation between reference surfaces."""

    def __init__(self, config, pupil):
        self.n = config['resolution']
        self.wavelength = config['wavelength_um'] * 1e-6
        diameter = config['diameter_m']
        self.dx = diameter / config['pupil_resolution']
        self.q = 1j * np.pi * (diameter / 2) ** 2 / self.wavelength
        self.ray = np.array([0., self.wavelength / diameter])  # one lambda/D
        self.field = np.pad(pupil, (self.n - pupil.shape[0]) // 2)

    @property
    def curvature(self):
        # Planar within a Rayleigh length, otherwise referenced to the waist.
        return 0 if abs(self.q.real) < self.q.imag else 1 / self.q.real

    def chirp(self, power):
        x = (np.arange(self.n) - self.n // 2) * self.dx
        phase = np.exp(1j * np.pi * power / self.wavelength * x**2)
        self.field *= phase
        self.field *= phase[:, None]

    def lens(self, focal_length):
        incoming = self.curvature
        self.q = 1 / (1 / self.q - 1 / focal_length)
        self.ray[1] -= self.ray[0] / focal_length
        self.chirp(incoming - 1 / focal_length - self.curvature)

    def fourier(self, distance):
        # HCIPy fields are densities. Convert to square-root pixel power and
        # remove the conventional 1/i prefactor to compare envelope phases.
        pitch = abs(distance) * self.wavelength / (self.n * self.dx)
        src, dst = grid(self.n, self.dx), grid(self.n, pitch)
        wave = hp.Wavefront(hp.Field(self.field.ravel(), src), self.wavelength)
        if distance > 0:
            out = hp.FraunhoferPropagator(src, dst, distance).forward(wave)
        else:
            out = hp.FraunhoferPropagator(dst, src, -distance).backward(wave)
        self.field = np.asarray(out.electric_field.shaped) * (
            1j * np.sign(distance) * pitch / self.dx)
        self.dx = pitch

    def planar(self, distance):
        if abs(distance) < 1e-12:
            return
        plane = grid(self.n, self.dx)
        wave = hp.Wavefront(hp.Field(self.field.ravel(), plane), self.wavelength)
        fresnel = hp.FresnelPropagator(plane, distance, num_oversampling=1, zero_padding=1)
        out = fresnel.forward(wave)
        self.field = np.asarray(out.electric_field.shaped) * np.exp(
            -2j * np.pi / self.wavelength * distance)

    def propagate(self, distance):
        start = self.q.real
        spherical = self.curvature != 0
        self.q += distance
        self.ray[0] += distance * self.ray[1]
        if spherical:
            self.fourier(-start)
            self.chirp(-1 / start)
            start = 0.
        if self.curvature:
            self.planar(-start)
            self.chirp(self.curvature)
            self.fourier(self.q.real)
        else:
            self.planar(self.q.real - start)

    def apply(self, step):
        op = step['op']
        if op == 'propagate':
            self.propagate(step['distance_m'])
        elif op == 'lens':
            self.lens(step['focal_length_m'])
        elif op == 'multiply':
            self.field *= step['amplitude']
        elif op in ('circular_aperture', 'circular_obscuration'):
            mask = disk(self.n, step['radius_m'] / self.dx)
            self.field *= mask if op == 'circular_aperture' else 1 - mask
        elif op == 'circular_mask':
            plane = grid(self.n, self.dx)
            holes = [hp.make_circular_aperture(2 * c['radius_m'], (c['x_m'], c['y_m']))
                     for c in step['circles']]
            inside = np.maximum.reduce([hole(plane).shaped for hole in holes])
            if step['mode'] not in ('transmit', 'reflect'):
                raise ValueError(step['mode'])
            self.field *= inside if step['mode'] == 'transmit' else 1 - inside
        else:
            raise ValueError(op)


def integrate(image, camera):
    # Fractional area overlap, independently integrated along each detector axis.
    weights = []
    for axis, n in enumerate(camera['output_shape']):
        scale = camera['output_sampling_m'][axis] / camera['input_sampling_m'][axis]
        edges = (np.arange(n + 1) + 0.5 - camera['output_center_pixel'][axis]) * scale
        source = np.arange(image.shape[axis]) + 1 - camera['input_center_pixel'][axis]
        cumulative = np.clip(edges[:, None] - source + 0.5, 0, 1)
        weights.append(np.diff(cumulative, axis=0))
    return weights[0] @ image @ weights[1].T


def reference(nodes, amplitude, opd, clear):
    config = nodes[0]['config']
    phase = 2 * np.pi * opd / (config['wavelength_um'] * 1e-6)
    relay = Relay(config, amplitude * np.exp(1j * phase))
    for step in config['steps']:
        if clear and step['op'] == 'circular_obscuration':
            continue
        relay.apply(step)
    image = abs(relay.field)**2
    scale = relay.ray[0] / relay.dx
    if len(nodes) == 2:
        return integrate(image, nodes[1]['config']), None, scale
    return image, relay.field, scale


def relative_error(label, actual, expected):
    error = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
    print(f'{label}: {error:.6g}', flush=True)
    if not np.isfinite(error):
        raise AssertionError(f'{label} nonfinite error')
    return error


def check(label, actual, expected, tolerance):
    if relative_error(label, actual, expected) > tolerance:
        raise AssertionError(f'{label} exceeds {tolerance:g}')


def samples(output, stem, shape, dtype):
    return np.fromfile(output / stem, dtype=dtype).reshape(shape, order='F')


def photometry(images, scale, incident):
    # Scale and orientation from the unit-angle ray, never from the fitted PSF.
    n = images['clear_flat'].shape[0]
    axis = (np.arange(n) - n // 2) / scale
    r = np.hypot(axis[:, None], axis)
    peak = images['clear_flat'].max()
    flat = images['scc_unfringed_flat']
    contrast = np.array([flat[(r >= a) & (r < a + 1)].mean() / peak
                         for a in range(2, 10)])
    core = np.hypot(axis[:, None] + 2, axis - 5) <= 1
    companion = images['scc_unfringed_companion']
    clear = images['clear_companion']
    for image in (companion, clear):
        peak_pixel = np.unravel_index(image.argmax(), image.shape)
        np.testing.assert_allclose(peak_pixel, n // 2 + scale * np.array([-2, 5]), atol=0.5)
    # The occulter redistributes light at the finite Lyot stop. This ratio
    # can exceed one, so report both fractions of the incident power too.
    fractions = np.array([companion[core].sum(), clear[core].sum()]) / incident
    return contrast, fractions


def compare(root, output, profiles):
    camera = profiles == ['camera']
    # Each native Julia matrix [x,y] is contiguous in x, exactly NumPy C [y,x].
    opd, amp = np.fromfile(output / 'native.bin', 'f4').reshape(2, 240, 240).astype(float)
    incident = np.sum(amp**2)
    y, x = (np.indices(opd.shape) - 120) / 240
    tilt = 40e-9 * (x - 0.4 * y)
    inputs = dict(gpi=opd, flat=np.zeros_like(opd), plus=tilt, minus=-tilt,
                  companion=1.55e-6 * (5*x - 2*y))
    expected = {}
    results = {(profile, backend): {} for profile in profiles for backend in ('cpu', 'cuda')}
    directory = root / 'cal2' / 'generated'
    if camera:
        directory /= 'camera-cred2-f32'
    for branch in ('scc', 'scc_unfringed', 'llowfs'):
        nodes = yaml.safe_load((directory / (branch + '.yaml')).read_text())['nodes']
        cases = ['gpi'] if camera else ['gpi', 'flat', 'plus', 'minus']
        if branch == 'scc_unfringed' and not camera:
            cases += ['companion', 'clear_flat', 'clear_companion']
        for case in cases:
            clear = case.startswith('clear_')
            stem = case if clear else branch + '_' + case
            ref, field, scale = reference(nodes, amp, inputs[case.removeprefix('clear_')], clear)
            expected[stem] = ref
            if branch == 'scc_unfringed':
                plate_scale = scale
            for (profile, backend), bank in results.items():
                single = profile != 'reference'
                tag = (profile + '_' if single else '') + stem + '.' + backend
                image = samples(output, tag, ref.shape, 'f4' if single else 'f8').astype(float)
                if not 0 < image.sum() <= incident:
                    raise AssertionError(f'{tag} violates passivity')
                bank[stem] = image
                check(tag + ' image', image, ref, 5e-3 if single else 1e-8)
                check(tag + ' flux', image.sum(), ref.sum(), 1e-3 if single else 1e-8)
                if field is not None:
                    measured = samples(output, tag + '.field', ref.shape, 'c8' if single else 'c16')
                    check(tag + ' envelope', measured, field, 5e-3 if single else 1e-8)
                    if single and branch == 'scc' and case == 'gpi':
                        axis = (np.arange(len(field)) - len(field) // 2) / scale
                        core = np.hypot(axis[:, None], axis) < 10
                        check(tag + ' envelope inside 10 lambda/D',
                              measured[core], field[core], 5e-3)

    def difference(bank, case):
        return bank['scc_' + case] - bank['scc_unfringed_' + case]

    def response(bank):
        return bank['llowfs_plus'] - bank['llowfs_minus']

    for (profile, backend), bank in results.items():
        tag = profile + '.' + backend
        single = profile != 'reference'
        for case in (['gpi'] if camera else ['gpi', 'flat', 'plus', 'minus']):
            check(tag + ' SCC difference ' + case, difference(bank, case),
                  difference(expected, case), 1e-2 if single else 1e-7)
        if not camera:
            check(tag + ' LLOWFS signed response', response(bank), response(expected),
                  1e-2 if single else 1e-7)
            curve, transmission = photometry(bank, plate_scale, incident)
            ref_curve, ref_transmission = photometry(expected, plate_scale, incident)
            print('2–10 lambda/D annuli', curve, 'core fractions', transmission,
                  'ratio', transmission[0] / transmission[1])
            np.testing.assert_allclose(curve, ref_curve, rtol=5e-3 if single else 1e-8, atol=0)
            print(tag, 'worst annulus', np.max(abs(curve / ref_curve - 1)))
            check(tag + ' companion', transmission, ref_transmission, 1e-3 if single else 1e-8)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('simulations', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--profile', choices=['reference', 'matched', 'camera', 'all'],
                        default='all')
    args = parser.parse_args()
    if args.profile == 'all':
        compare(args.simulations, args.output, ['reference', 'matched'])
        compare(args.simulations, args.output, ['camera'])
    else:
        compare(args.simulations, args.output, [args.profile])
