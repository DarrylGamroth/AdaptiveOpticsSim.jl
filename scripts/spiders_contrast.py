"""Independent double-precision SPIDERS SCC reference from instrument data.

Run with the simulations repository and an output TOML path. No AOS or
Proper products enter the calculation. Distances, wavelengths and pitches
are in metres. Arrays use the instrument's first and second axes.
"""
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import sys

from astropy.io import fits
import numpy as np
from scipy import fft, ndimage, signal
import yaml


def aperture(r, radius, samples=65):
    """Fractional area of each cell inside a circular stop, in pixel units."""
    distance = np.hypot.outer(r, r)
    fraction = (distance < radius).astype(float)
    i, j = np.where(abs(distance - radius) <= np.sqrt(0.5))
    sub = (np.arange(samples) + 0.5) / samples - 0.5
    # Integrate each vertical chord clipped by the top and bottom of the cell.
    half = np.sqrt(np.maximum(0, radius**2 - (r[i, None] + sub)**2))
    y = r[j, None]
    height = np.minimum(half, y + 0.5) - np.maximum(-half, y - 0.5)
    fraction[i, j] = np.maximum(height, 0).mean(axis=1)
    return fraction


def focal_mask(transmission, r, pitch_ratio):
    """Evaluate the band-limited multiplier by two chirp-Z transforms."""
    n = len(transmission)
    # Filter the departure from unit transmission with the specified radial
    # super-Gaussian. The cutoff is 90% of the output Nyquist frequency.
    spectrum = fft.fftshift(fft.fft2(fft.ifftshift(transmission - 1))) / n**2
    k = np.arange(n) - n // 2
    cutoff = 0.45 * n / pitch_ratio
    use = np.abs(k) <= 1.5 * cutoff
    k = k[use]
    coeff = spectrum[np.ix_(use, use)] * np.exp(-(np.hypot.outer(k, k) / cutoff)**40)
    inside = abs(r * pitch_ratio) <= n / 2
    positions = r[inside] * pitch_ratio / n
    transform = signal.ZoomFFT(len(k), [-positions[0], -positions[-1]],
                               len(positions), fs=1, endpoint=True)
    phase = np.exp(2j * np.pi * k[0] * positions)
    mask = np.ones((len(r), len(r)), complex)
    mask[np.ix_(inside, inside)] += transform(transform(coeff).T).T * np.outer(phase, phase)
    return mask


def relay(steps, pupil, wavelength, diameter, n, load):
    """Compile a scalar paraxial relay into unitary maps on cell amplitudes."""
    r = np.arange(n) - n // 2
    radius2 = r[:, None]**2 + r[None, :]**2
    pitch = diameter / len(pupil)
    q = 1j * np.pi * (diameter / 2)**2 / wavelength
    b, d = 0.0, 1.0  # ray height and slope for unit incident angle
    operations = []

    def phase(curvature):
        return np.exp(1j * np.pi * pitch**2 * curvature / wavelength * radius2)

    def curvature(q):
        # Factor out the spherical reference outside two Rayleigh lengths.
        return 1 / q.real if abs(q.real) > 2 * q.imag else 0.0

    def multiply(array, name=None):
        operations.append((name, lambda u: u * array))

    for step in steps:
        op = step["op"]
        if op in ("propagate", "propagate_to_focus"):
            z = step["distance_m"] if op == "propagate" else step["offset_m"] - q.real
            b += z * d
            c0, c1 = curvature(q), curvature(q + z)
            # Removing the two reference spheres gives a ray matrix with
            # A=1+z c0, B=z, C=c0−A c1, D=1−z c1. For C=0, factor it into
            # propagation over B/A and a signed change of transverse scale.
            a = 1 + z * c0
            if bool(c0) == bool(c1):
                np.testing.assert_allclose(c0 - a*c1, 0, atol=1e-12)
                frequency = fft.fftfreq(n, pitch)
                transfer = np.exp(-1j * np.pi * wavelength * z / a *
                                  (frequency[:, None]**2 + frequency[None, :]**2))
                operations.append((None, lambda u, h=transfer: fft.ifft2(h * fft.fft2(u))))
                if a < 0:
                    operations.append((None, lambda u: np.roll(u[::-1, ::-1], (1, 1), (0, 1))))
                pitch *= abs(a)
            else:
                # At a focus, use the Fresnel integral as a chirped Fourier sum.
                multiply(phase(a / z))
                transform = fft.fft2 if z > 0 else fft.ifft2
                operations.append((None, lambda u, f=transform:
                                   fft.fftshift(f(fft.ifftshift(u), norm="ortho"))))
                pitch = wavelength * abs(z) / (n * pitch)
                multiply(phase(1 / z - c1))
            q += z
        elif op == "lens":
            power = 1 / step["focal_length_m"]
            d -= b * power
            after = 1 / (1 / q - power)
            multiply(phase(curvature(q) - power - curvature(after)))
            q = after
        elif op == "circular_aperture":
            multiply(aperture(r, step["radius_m"] / pitch))
        elif op == "sampled_mask":
            mask = load(step["amplitude"])
            np.testing.assert_equal(step["center_pixel"], np.array(mask.shape) // 2 + 1)
            if step["name"] == "focal_plane_mask":
                assert step["resampling"] == "band_limited" and step["outside_amplitude"] == 1
                transmission = mask * np.exp(2j * np.pi * load(step["opd"]) / wavelength)
                dy, dx = step["sampling_m"]
                assert dy == dx
                multiply(focal_mask(transmission, r, pitch / dy), step["name"])
            else:
                # The apodizer and Lyot planes are sampled on the propagation grid.
                np.testing.assert_allclose(step["sampling_m"], pitch, rtol=1e-10)
                multiply(mask)
        elif op != "add_opd" or step["name"] != "measured_dm":
            raise ValueError(step)  # The control has a flat DM.

    def propagate(separation, clear):
        tilt = np.arange(len(pupil)) - (len(pupil) - 1) / 2
        wave = pupil * np.exp(2j * np.pi * separation * tilt[:, None] / len(pupil))
        wave = np.pad(wave, (n - len(pupil)) // 2)
        for name, apply in operations:
            if not (clear and name == "focal_plane_mask"):
                wave = apply(wave)
        return abs(wave)**2

    return propagate, abs(b) * wavelength / diameter, pitch


def camera(image, pixels):
    """Integrate native cells by differencing an interpolated summed-area table."""
    np.testing.assert_equal(pixels["input_shape"], image.shape)
    edges = []
    for size, ori, start, dx, step in zip(
            pixels["output_shape"], pixels["output_center_pixel"], pixels["input_center_pixel"],
            pixels["input_sampling_m"], pixels["output_sampling_m"], strict=True):
        edges.append(start - 0.5 + (np.arange(size + 1) - ori + 0.5) * step / dx)
    table = np.pad(image.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    integral = ndimage.map_coordinates(table, np.meshgrid(*edges, indexing="ij"), order=1)
    return np.diff(np.diff(integral, axis=0), axis=1)


def generate(root, output):
    optics = root / "spiders" / "optics" / "generated"
    bindings = yaml.safe_load((optics / "bindings.yaml").read_text())

    @cache
    def load(key):
        binding = bindings[key]
        path = root / "spiders" / binding["path"]
        assert sha256(path.read_bytes()).hexdigest() == binding["sha256"]
        assert binding["axes"] == [1, 2] and binding["hdu"] == 1
        return fits.getdata(path).T.astype(float)

    lines = ["# Generated by scripts/spiders_contrast.py"]
    for name in ("scc_unfringed", "scc"):
        doc = yaml.safe_load((optics / "proper" / (name + ".yaml")).read_text())
        train, detector = (node["config"] for node in doc["nodes"])
        propagate, scale, pitch = relay(train["steps"], load("pupil_amplitude"),
            train["wavelength_um"] * 1e-6, train["diameter_m"], train["resolution"], load)
        scale /= detector["output_sampling_m"][0]
        np.testing.assert_allclose(detector["input_sampling_m"], pitch, rtol=1e-4)
        radii = np.arange(1, 16)
        separations = [0, 1, 2, 3, 4, 5, 6, 8, 10, 12]
        throughput = []
        for separation in separations:
            clear = camera(propagate(separation, True), detector)
            masked = camera(propagate(separation, False), detector)
            throughput.append(float(masked.sum() / clear.sum()))
            if separation == 0:
                peak = float(clear.max())
                center = (len(clear) - 1) / 2
                r = np.arange(len(clear)) - center
                annulus = np.floor(np.hypot.outer(r, r) / scale + 0.5)
                contrast = [float(masked[annulus == i].mean() / peak) for i in radii]
        lines.extend(["", f"[{name}]"])
        for key, values in dict(pixels_per_lambda_d=scale, clear_peak=peak, radii=radii.tolist(),
                                contrast=contrast, separations=separations, throughput=throughput).items():
            lines.append(f"{key} = {json.dumps(values, allow_nan=False)}")
    output.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
