import argparse
import json
import tomllib
from pathlib import Path

import numpy as np
from scipy.special import ndtr

parser = argparse.ArgumentParser(description="Compare saved AOS and SPECULA SH images and kernels")
parser.add_argument("directory", type=Path)
parser.add_argument("--devices", nargs="+", choices=("cpu", "cuda"), default=("cpu", "cuda"))
args = parser.parse_args()
directory = args.directory
config = tomllib.loads(Path(__file__).with_name("cases.toml").read_text())
n = config["lenslets"]
pixels = config["pixels"]
diameter = config["diameter_m"]
arcsec = 180 * 3600 / np.pi
scale = arcsec * config["wavelength_m"] / (diameter / n) / 2
devices = args.devices
cases = ("baseline", "single", "multilayer", "wide", "wide_large_period")


def relative(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def moments(spots, coordinates):
    assert np.all(np.isfinite(spots))
    totals = spots.sum(axis=(1, 2))
    assert np.all(totals > 0)
    x = (spots * coordinates[None, None, :]).sum(axis=(1, 2)) / totals
    y = (spots * coordinates[None, :, None]).sum(axis=(1, 2)) / totals
    var_x = (spots * (coordinates[None, None, :] - x[:, None, None]) ** 2).sum(axis=(1, 2)) / totals
    var_y = (spots * (coordinates[None, :, None] - y[:, None, None]) ** 2).sum(axis=(1, 2)) / totals
    return np.stack([x, y, np.sqrt(var_x), np.sqrt(var_y)], axis=1)


def tiled(frame):
    return frame.reshape(n, pixels, n, pixels).transpose(0, 2, 1, 3).reshape(n * n, pixels, pixels)


def frames(device, name):
    aos = np.fromfile(directory / f"aos-{device}-{name}.frame", dtype="<f8").reshape(n*pixels, n*pixels)
    spec = np.load(directory / f"specula-{device}-{name}.frame.npy")
    physical = np.load(directory / f"specula-{device}-{name}.physical.npy")
    return aos, spec, physical


def kernels(device, name, pad):
    raw = np.fromfile(directory / f"aos-{device}-{name}.spectrum", dtype="<c16")
    if raw.size == n * n * pad**2:
        aos_side = pad
    elif raw.size == n * n * (2 * pad)**2:
        aos_side = 2 * pad
    else:
        raise ValueError(f"Unexpected AOS kernel spectrum size for {device} {name}: {raw.size}")
    aos = np.fft.fftshift(np.fft.ifft2(raw.reshape(n*n, aos_side, aos_side)).real, axes=(-2, -1))
    raw = np.load(directory / f"specula-{device}-{name}.spectrum.npy")
    # SPECULA stores the half-period translation in the spectrum and omits
    # the inverse FFT normalization when applying it.
    spec = np.fft.irfft2(raw, s=(pad, pad), axes=(-2, -1), norm="forward")
    return aos, spec


def metrics(aos, spec, coordinates):
    a, s = moments(aos, coordinates), moments(spec, coordinates)
    return {
        "max_centroid_distance_arcsec": float(np.max(np.linalg.norm(a[:, :2] - s[:, :2], axis=1))),
        "max_axis_rms_width_difference_arcsec": float(np.max(abs(a[:, 2:] - s[:, 2:]))),
        "relative_l2_aos_to_specula": relative(aos, spec),
        "aos_moments": a.tolist(),
        "specula_moments": s.tolist(),
    }


def geometry(case, period, pad):
    heights = np.array(case["altitudes"])
    weights = np.array(case["weights"]) / sum(case["weights"])
    focus = 1 / np.dot(weights, 1 / heights)
    axis = (np.arange(n) - (n - 1) / 2) * diameter / n
    x, y = np.meshgrid(axis, axis)
    launch_x, launch_y = case["launch"]
    baselines = np.stack([x.ravel() + launch_y, y.ravel() - launch_x], axis=1)
    centers = baselines[:, None, :] * (arcsec * (1 / heights - 1 / focus))[None, :, None]
    sigma = case["fwhm"] / np.sqrt(8 * np.log(2))
    variances = (centers**2 * weights[None, :, None]).sum(axis=1)
    def retained(sigmas):
        cdf = ndtr((period / 2 - centers) / sigmas[None, :, None])
        cdf -= ndtr((-period / 2 - centers) / sigmas[None, :, None])
        return (cdf.prod(axis=2) * weights).sum(axis=1)
    aos_sigma = np.full_like(heights, sigma)
    spec_sigma = sigma * focus / heights
    coordinates = (np.arange(pad) - pad // 2) * scale

    def gaussian_samples(sigmas, periodic):
        offsets = coordinates[None, None, None, :] - centers[:, :, :, None]
        shifts = range(-2, 3) if periodic else (0,)
        samples = sum(np.exp(-0.5 * ((offsets + shift * period) /
                                    sigmas[None, :, None, None])**2)
                      for shift in shifts)
        density = weights[None, :] / (2 * np.pi * sigmas[None, :]**2)
        image = np.einsum("nly,nlx,nl->nyx", samples[:, :, 1], samples[:, :, 0], density)
        return image / image.sum(axis=(1, 2), keepdims=True)

    references = (gaussian_samples(aos_sigma, False), gaussian_samples(spec_sigma, True))
    return {
        "focus_m": float(focus),
        "max_lobe_axis_offset_arcsec": float(np.max(abs(centers))),
        "aos_min_continuous_kernel_fraction_inside_period": float(min(retained(aos_sigma))),
        "specula_min_continuous_kernel_fraction_inside_period": float(min(retained(spec_sigma))),
        "aos_ideal_axis_rms_widths_arcsec": np.sqrt(variances + np.dot(weights, aos_sigma**2)).tolist(),
        "specula_ideal_axis_rms_widths_arcsec": np.sqrt(variances + np.dot(weights, spec_sigma**2)).tolist(),
    }, references


summary = {"pixel_scale_arcsec": scale, "cases": {}}
coords = (np.arange(pixels) - (pixels - 1) / 2) * scale
for name in cases:
    case = config[name]
    pad = 2 * case["resolution"] // n
    period = pad * scale
    report = summary["cases"][name] = {"period_arcsec": period}
    if "altitudes" in case:
        report["analytic"], kernel_references = geometry(case, period, pad)
    for device in devices:
        a, native, physical = frames(device, name)
        result = report[device] = {
            "detector": metrics(tiled(a), tiled(physical), coords),
            "aos_photons_per_s": float(a.sum()),
            "specula_physical_photons_per_s": float(physical.sum()),
            "specula_native_photons_per_s": float(native.sum()),
            "aos_lenslet_photons_per_s": tiled(a).sum(axis=(1, 2)).tolist(),
            "specula_physical_lenslet_photons_per_s": tiled(physical).sum(axis=(1, 2)).tolist(),
            "native_frame_relative_l2": relative(a, native),
            "shape_only_relative_l2": relative(a / a.sum(), physical / physical.sum()),
        }
        if "altitudes" in case:
            a, s = kernels(device, name, pad)
            coordinates = (np.arange(pad) - pad // 2) * scale
            if a.shape[1] == pad:
                result["kernel"] = metrics(a, s, coordinates)
                result["max_kernel_unit_flux_error"] = float(max(
                    np.max(abs(a.sum(axis=(1, 2)) - 1)), np.max(abs(s.sum(axis=(1, 2)) - 1))))
                for model, k, reference in zip(("aos", "specula"), (a, s), kernel_references):
                    result[f"{model}_kernel_relative_l2_to_analytic_samples"] = relative(k, reference)
                    rms = np.array(result["kernel"][f"{model}_moments"])[:, 2:]
                    ideal = report["analytic"][f"{model}_ideal_axis_rms_widths_arcsec"]
                    result[f"{model}_kernel_max_ideal_width_error_arcsec"] = float(np.max(abs(rms-ideal)))
            else:
                aos_coordinates = (np.arange(2 * pad) - pad) * scale
                result["kernel"] = {
                    "aos_grid_side": 2 * pad,
                    "specula_grid_side": pad,
                    "aos_moments": moments(a, aos_coordinates).tolist(),
                    "specula_moments": moments(s, coordinates).tolist(),
                    "aos_retained_mass_by_lenslet": a.sum(axis=(1, 2)).tolist(),
                }
    if set(devices) == {"cpu", "cuda"}:
        report["cpu_cuda_frame_relative_l2"] = dict(zip(
            ("aos", "specula_native", "specula_physical"),
            [relative(gpu, cpu) for cpu, gpu in zip(frames("cpu", name), frames("cuda", name))],
        ))

# Independent flat-square-pupil diffraction oracle. Sample the same
# finite geometric series at detector centers and on a finer integration grid.
subap_samples = config["baseline"]["resolution"] // n
period = 2 * subap_samples * scale
pitch = diameter / config["baseline"]["resolution"]

def flat_reference(samples_per_pixel):
    offsets = ((np.arange(samples_per_pixel) + 0.5) / samples_per_pixel - 0.5) * scale
    frequency = (coords[:, None] + offsets) / period
    intensity = (subap_samples * np.sinc(subap_samples * frequency) / np.sinc(frequency))**2
    integral = intensity.mean(axis=1) * scale * pitch / period
    return np.tile(np.outer(integral, integral), (n, n))

aos_reference, specula_reference = flat_reference(1), flat_reference(128)
for device in devices:
    aos, _, physical = frames(device, "baseline")
    summary["cases"]["baseline"][device]["aos_l2_to_midpoint_diffraction"] = relative(aos, aos_reference)
    summary["cases"]["baseline"][device]["specula_l2_to_integrated_diffraction"] = relative(physical, specula_reference)

for device in devices:
    summary[f"{device}_wide_period_frame_change"] = dict(zip(
        ("aos", "specula_native", "specula_physical"),
        [relative(small, large) for small, large in zip(
            frames(device, "wide"), frames(device, "wide_large_period"))],
    ))
print(json.dumps(summary, indent=2))
