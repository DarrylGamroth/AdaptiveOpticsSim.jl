"""Generate the small complex-field fixture using MIT-licensed HCIPy.

Run with the pinned HCIPy checkout on PYTHONPATH. No AOS output is read.
See test/reference_propagation/README.md for the convention and attribution.
"""
import json
from pathlib import Path
import subprocess

import hcipy as hp
import numpy as np

PIN = "69ec95b372e3dc6fc16b34cde8291feeffb13cc9"
root = Path(hp.__file__).resolve().parents[1]
revision = subprocess.check_output(["git", "-C", root, "rev-parse", "HEAD"], text=True).strip()
if revision != PIN:
    raise ValueError(f"Expected HCIPy {PIN}, got {revision}")

# Use HCIPy's x-fast flat arrays as Julia's vec with axis 1 = x.
dx, dy, du, dv = 0.003, 0.002, 2.3e-5, 4.1e-5
pupil = hp.make_uniform_grid([5, 4], [5*dx, 4*dy])
focal = hp.make_uniform_grid([3, 6], [3*du, 6*dv], center=[1.1e-5, -3.3e-6])
x, y = pupil.x / dx, pupil.y / dy
a = (1 + 0.1*x) * np.exp(1j*(0.33*x - 0.27*y))
m = x/2 - y/3
prop = hp.FraunhoferPropagator(pupil, focal, focal_length=1)
density = a / np.sqrt(dx*dy)
to_cell = 1j * np.sqrt(du*dv)


def write_field(stream, key, values):
    for suffix, samples in [("real", values.real), ("imag", values.imag)]:
        print(f"{key}_{suffix} = {json.dumps(samples.tolist(), allow_nan=False)}", file=stream)


path = Path(__file__).parents[1] / "test/reference_propagation/field_response.toml"
with path.open("w") as out:
    print(f'hcipy = "{revision}"', file=out)
    for wavelength in (650e-9, 820e-9):
        print(f"\n[[cases]]\nwavelength = {wavelength}", file=out)
        for kind in ("opd", "phase", "amplitude", "field"):
            mode = m * (1 + 0.4j) / np.sqrt(dx*dy) if kind == "field" else m
            linear = hp.linearize_optical_system(
                prop, density, hp.ModeBasis([mode]), wavelength, mode_type=kind)
            if kind == "opd":
                write_field(out, "reference", linear.static_field * to_cell)
            write_field(out, kind, linear.field_response[0] * to_cell)
        clear = prop(hp.Wavefront(pupil.ones()/np.sqrt(dx*dy), wavelength))
        star = np.abs(linear.static_field * to_cell)**2
        print(f"mean_contrast = {np.mean(star)/np.max(clear.power)}", file=out)
        print(f"crop_throughput = {np.sum(star)/np.sum(np.abs(a)**2)}", file=out)
