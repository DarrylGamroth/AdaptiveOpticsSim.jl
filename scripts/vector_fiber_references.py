#!/usr/bin/env python3
"""Generate independent, small vector-optics and fiber fixtures with HCIPy.

Set PYTHONPATH to a checkout of ehpor/hcipy at REFERENCE_REVISION. Run from
any working directory. Only the reference generator requires Python.
"""

from importlib.metadata import version
from pathlib import Path
import subprocess

import hcipy as hp
import numpy as np

REFERENCE_REVISION = "69ec95b372e3dc6fc16b34cde8291feeffb13cc9"
PROJECT_ROOT = Path(__file__).resolve().parents[1]


def row(name, values):
    return f"{name} = [{', '.join(format(float(x), '.17g') for x in np.ravel(values))}]\n"


def complex_rows(name, values):
    return row(f"{name}_real", values.real) + row(f"{name}_imag", values.imag)


def vector_optics():
    grid = hp.make_pupil_grid((6, 5), (6 * 0.17, 5 * 0.23)).shifted((0.03, -0.08))
    phase = 0.7 * grid.x - 0.5 * grid.y + 0.03
    field = np.exp(0.2 * grid.x + 1j * (0.4 * grid.y + 0.17 * grid.x))
    vector = np.array([0.4 + 0.1j, -0.2 + 0.6j])
    polarized = hp.Wavefront(hp.Field(vector[:, None] * field, grid), 700e-9)
    retarder = hp.LinearRetarder(-2.96, hp.Field(phase / 2, grid))
    app = retarder(polarized)
    circular_phase = 2 * np.arctan2(grid.y - 0.07, grid.x - 0.12)
    vortex = hp.LinearRetarder(-2.96, hp.Field(circular_phase / 2, grid))(polarized)
    entrance = np.eye(2)[:, :, None] * field
    ensemble = hp.Wavefront(hp.Field(entrance, grid), 700e-9, [1, 0.24, -0.32, 0.18])
    stokes = hp.LinearPolarizer(0.43)(retarder(ensemble)).stokes_vector
    return (
        "[vector]\n"
        + row("origin", (grid.x[0], grid.y[0]))
        + complex_rows("input", np.asarray(field))
        + complex_rows("app_x", np.asarray(app.electric_field[0]))
        + complex_rows("app_y", np.asarray(app.electric_field[1]))
        + complex_rows("vortex_x", np.asarray(vortex.electric_field[0]))
        + complex_rows("vortex_y", np.asarray(vortex.electric_field[1]))
        + "".join(row(f"stokes_{i}", stokes[i]) for i in range(4))
    )


def fiber_optics():
    grid = hp.make_pupil_grid((6, 5), (6 * 0.17, 5 * 0.23)).shifted((0.03, -0.08))
    grid.weights = 0.01 + 0.0007 * np.arange(grid.size)
    field = np.exp(0.2 * grid.x + 1j * (0.4 * grid.y + 0.17 * grid.x))
    vector = np.array([0.4 + 0.1j, -0.2 + 0.6j])
    polarized = hp.Wavefront(hp.Field(vector[:, None] * field, grid), 700e-9)
    gaussian = hp.make_gaussian_fiber_mode(0.63)
    injector = hp.SingleModeFiberInjection(grid, gaussian, (0.14, -0.11))
    injected = injector(polarized).electric_field
    basis = np.stack(
        [(grid.x < 0) * np.exp(0.9j * grid.y), (grid.x > 0) * np.exp(-1.1j * grid.x)],
        axis=1,
    )
    lantern = hp.PhotonicLantern(hp.ModeBasis(basis, grid))
    modal = np.asarray(lantern(polarized).electric_field)
    mixer = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
    ports = modal @ mixer.T
    result = (
        "\n[fiber]\n"
        + row("weights", grid.weights)
        + complex_rows("gaussian", np.asarray(injected))
        + complex_rows("modal", modal.T.ravel(order="F"))
        + complex_rows("lantern", ports.T.ravel(order="F"))
    )

    grid = hp.make_pupil_grid(192, 8)
    test = np.exp(-0.4 * ((grid.x - 0.4) ** 2 + (grid.y + 0.7) ** 2)) * np.exp(
        1j * (0.32 * grid.x + 0.17 * grid.y)
    )
    lp_field = hp.Wavefront(hp.Field(test, grid), 700e-9)
    for v in (1.5, 2.6, 4.3, 6.0):
        modes, cladding_rates = hp.make_lp_modes(grid, v, 1, return_betas=True)
        out = hp.PhotonicLantern(modes, normalize_modes=False)(lp_field)
        result += f"\n[lp_{int(v * 10)}]\n"
        result += row("w", cladding_rates)
        result += f"relative_power = {float(out.total_power/lp_field.total_power):.17g}\n"
    return result


def diffraction_workflows():
    result = ""
    for n in (40, 80):
        pupil = hp.make_pupil_grid(n, 1.5)
        aperture = hp.evaluate_supersampled(hp.make_circular_aperture(1), pupil, 8)
        stop = hp.make_circular_aperture(0.88)(pupil)
        plus = np.array([1, 1j]) / np.sqrt(2)
        for wavelength_nm in (600, 700, 830):
            wavelength = wavelength_nm * 1e-9
            wf = hp.Wavefront(hp.Field(plus[:, None] * np.asarray(aperture), pupil), wavelength)
            wf.total_power = 1
            focal = hp.make_pupil_grid(3 * n, wavelength / pupil.delta[0])
            prop = hp.FraunhoferPropagator(pupil, focal)
            mask_angle = hp.Field(np.arctan2(focal.y, focal.x), focal)
            mask = hp.LinearRetarder(-np.pi * 700 / wavelength_nm, mask_angle)
            after = np.asarray(prop.backward(mask(prop(wf))).electric_field * stop)
            before = np.asarray(wf.electric_field * stop)
            p0 = np.sum(abs(before) ** 2) * pupil.weights
            same = np.sum(abs(plus.conj() @ after) ** 2) * pupil.weights / p0
            converted = np.sum(abs(plus @ after) ** 2) * pupil.weights / p0
            result += f"\n[vortex_{n}_{wavelength_nm}]\nsame = {same:.17g}\nconverted = {converted:.17g}\n"
            indices = [(n // 4) * (n + 2), n * (n // 2) + n // 2, n * (n // 2) + n // 3]
            result += complex_rows("x", after[0, indices] * np.sqrt(pupil.weights))
            result += complex_rows("y", after[1, indices] * np.sqrt(pupil.weights))

    wavelength = 700e-9
    pupil = hp.make_pupil_grid(96, 1.5)
    aperture = hp.evaluate_supersampled(hp.make_circular_aperture(1), pupil, 8)
    focal = hp.make_pupil_grid(96, 12 * wavelength)
    fiber = hp.SingleModeFiberInjection(focal, hp.make_gaussian_fiber_mode(1.44 * wavelength))
    nullers = [hp.VortexFiberNuller(pupil, fiber, charge) for charge in (0, 1, 2)]
    result += "\n[vfn]\n"
    for index, direction in enumerate((0, 0.6, 1, 1.4)):
        field = hp.Wavefront(aperture * np.exp(2j * np.pi * direction * pupil.x), wavelength)
        field.total_power = 1
        result += row(f"power_{index}", [float(nuller(field).total_power) for nuller in nullers])
    return result


def main():
    root = Path(hp.__file__).resolve().parents[1]
    revision = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
    if revision != REFERENCE_REVISION:
        raise ValueError(f"expected HCIPy {REFERENCE_REVISION}, got {revision}")
    result = (
        "# Generated by scripts/vector_fiber_references.py\n"
        f'hcipy_commit = "{revision}"\n'
        f'numpy_version = "{version("numpy")}"\n'
        f'scipy_version = "{version("scipy")}"\n\n'
        + vector_optics()
        + fiber_optics()
        + diffraction_workflows()
    )
    target = PROJECT_ROOT / "test" / "reference_propagation" / "vector_fiber_hcipy.toml"
    target.write_text(result)


if __name__ == "__main__":
    main()
