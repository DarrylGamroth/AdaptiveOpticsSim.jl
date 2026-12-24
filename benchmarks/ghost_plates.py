"""Optional CPU reference for ghost_plates.jl using SPECTRE and JAX.

Pass a tab-separated file of label, thickness (m), vacuum wavelength (m),
phase index, without a header, and an empty directory for reference arrays.
Use the same case order in Julia. The binary exchange uses native Float64
and ComplexF64 in column-major order.
"""

import argparse
import csv
import time
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
from spectre.glass import Coating
from spectre.propagators import fresnel_tf


def measure(label, f, *args):
    def run():
        return jax.block_until_ready(f(*args))

    result = run()
    for _ in range(5):
        run()
    times = []
    for _ in range(50):
        start = time.perf_counter_ns()
        run()
        times.append((time.perf_counter_ns() - start) * 1e-6)
    memory = f.lower(*args).compile().memory_analysis()
    print(label, "median/p95 ms", np.percentile(times, [50, 95]),
          "temporary bytes", memory.temp_size_in_bytes)
    return result


def plate(folder, number, thickness, wavelength, index):
    n = 256
    pitch = 0.0064 / n
    a, b = np.meshgrid(np.arange(n) / n, np.arange(n) / n, indexing="ij")
    incident = jnp.asarray(1 + (0.22 - 0.04j) * np.exp(2j * np.pi * (3*a - 2*b))
                           + (-0.09 + 0.17j) * np.exp(2j * np.pi * (11*a + 5*b)))
    r, t = Coating().coefficients(index, 1, wavelength)
    _, entrance = Coating().coefficients(1, index, wavelength)

    def propagate(u, theta):
        z = thickness + 1e-7 * theta[0]

        def step(v):
            return fresnel_tf(v, pitch, z / index, wavelength)

        first = step(u)
        direct = entrance * t * first
        echo = entrance * t * r**2 * (1 + theta[1]) * step(step(first))
        field = direct + jnp.exp(4j * jnp.pi * index * z / wavelength) * echo
        return direct, echo, jnp.abs(field) ** 2

    def intensity(theta):
        return propagate(incident, theta)[2].T.reshape(-1)

    origin = jnp.zeros(2)
    x = jnp.array([0.4, -0.7])
    w = 0.7 + jnp.cos(jnp.arange(1, n*n + 1) * 0.013)
    direct, echo, image = measure("propagate", jax.jit(propagate), incident, origin)
    _, push = measure("linearize", jax.jit(lambda p: jax.linearize(intensity, p)), origin)
    _, pull = measure("vjp setup", jax.jit(lambda p: jax.vjp(intensity, p)), origin)
    print("saved leaf bytes", [sum(a.nbytes for a in jax.tree.leaves(f)) for f in (push, pull)])
    v = measure("JVP", jax.jit(lambda f, d: f(d)), push, x)
    g = measure("VJP", jax.jit(lambda f, d: f(d)[0]), pull, w)
    for key, value in (("direct", direct), ("echo", echo), ("image", image),
                       ("jvp", v), ("vjp", g)):
        np.asarray(value.T).tofile(folder / f"{number}-{key}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    jax.config.update("jax_platforms", "cpu")
    assert jax.config.x64_enabled and jax.default_backend() == "cpu"
    print("JAX", jax.__version__, jax.default_backend())
    args.folder.mkdir(exist_ok=True)
    if any(args.folder.iterdir()):
        parser.error("supply an empty output directory")
    with args.cases.open() as stream:
        for i, (label, d, wavelength, index) in enumerate(csv.reader(stream, delimiter="\t"), 1):
            print("case", i, label, flush=True)
            plate(args.folder, i, float(d), float(wavelength), float(index))
