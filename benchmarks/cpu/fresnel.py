"""Run in the AOS root with SPECULA on PYTHONPATH."""
import os
import runpy
import sys
from pathlib import Path
from time import perf_counter_ns

import hcipy as hp
import hcipy._math.fft as fft
import numpy as np
import scipy.fft

assert fft._CPU_COUNT == scipy.fft.get_workers() == 1
assert len(os.sched_getaffinity(0)) == 1
refs = runpy.run_path('scripts/propagation_references.py')
dx, wavelength, z = refs['dx'], refs['wavelength'], 45.0
phase = np.exp(1j * (2 * np.pi / wavelength) * z)
work = Path(sys.argv[1])


def replay(n):
    i, j = np.indices((n, n)) / n - 0.5
    u = np.exp(-((i - .06)**2 + 1.5 * (j + .03)**2) * 20 + 1j * (7 * i - 3 * j))
    u.T.tofile(work / f'input{n}')
    model = refs['atmosphere'](n)
    plan, far = model.calc_propagators(z)
    assert not far
    buf = u.copy()
    grid = hp.make_pupil_grid(n, n * dx)
    wave = hp.Wavefront(hp.Field((u / dx).ravel(), grid), wavelength)
    drift = hp.FresnelPropagator(grid, z, num_oversampling=1, zero_padding=1)

    def specula():
        refs['angular_spectrum_propagation'](buf, plan, model.ft_ef1, np)
        return buf

    def hcipy():
        return drift(wave)

    methods = [('SPECULA', specula), ('HCIPy', hcipy)]
    expected = {}
    for k in range(-3, 21):
        for name, run in methods[::(-1 if k % 2 else 1)]:
            if name == 'SPECULA':
                np.copyto(buf, u)
            output = None
            start = perf_counter_ns()
            output = run()
            elapsed = (perf_counter_ns() - start) / 1e6
            if k >= 0:
                print(name, n, k, elapsed, sep=',')
            if k in (-1, 20):
                field = output if name == 'SPECULA' else output.electric_field.shaped * dx / phase
                if k == -1:
                    expected[name] = field.copy()
                    continue
                np.testing.assert_allclose(field, expected[name], rtol=2e-12, atol=1e-14)
                field.T.tofile(work / f'{name}{n}')


for size in (128, 480, 512, 1024):
    replay(size)
