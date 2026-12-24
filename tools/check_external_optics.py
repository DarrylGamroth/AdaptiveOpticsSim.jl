"""Opt-in CPU comparison with explicitly supplied, already available optics sources."""

import argparse
import gc
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import tracemalloc

import numpy as np

import export_optical_paths as compiler

SPECTRE = "336ba8db23a14b75e500c95f1472f102b1257b87"
SPIDERS_SIM = "5b9bdb92703d303aa9dc85e23c3e716162297fac"
MANIFEST = "7518b28527e3923a1f94e56f0e8e395719abae76074ac3cbe97abe0b5273a6b7"
TOOLS = Path(__file__).resolve().parent


def check_presets(presets):
    missing = compiler.PRESET_OPTIONS.keys() - presets.keys()
    extra = presets.keys() - compiler.PRESET_OPTIONS.keys()
    if missing or extra:
        raise ValueError(f"Upstream presets differ, missing {sorted(missing)}, extra {sorted(extra)}")
    for name, settings in presets.items():
        if settings.keys() != {"grid", "band", "ghosts", "detector"}:
            raise ValueError(f"Upstream keys differ for {name} — {sorted(settings)}")
        actual = dict(settings)
        detector = actual.pop("detector")
        actual["mtf"] = detector is not None and detector.mtf
        if actual != compiler.PRESET_OPTIONS[name]:
            raise ValueError(f"Upstream settings differ for {name} — {actual}")


def check_checkout(root, package, revision, products):
    if not (root / "src" / package / "__init__.py").is_file():
        raise ValueError(f"Missing {package} source at {root}")
    if compiler.revision(root) != revision:
        raise ValueError(f"Expected {package} revision {revision} at {root}")
    paths = ["src", "pyproject.toml"]
    if products and package == "spiders_sim":
        paths.append("models/physical15")
    changes = subprocess.check_output(
        ["git", "-C", str(root), "status", "--porcelain", "--untracked-files=all", "--", *paths],
        text=True)
    if changes:
        raise ValueError(f"Local changes in pinned {package} inputs at {root}")


def export_options(args, directory, mode):
    parser = compiler.argument_parser()
    options = parser.parse_args([
        "--spectre", str(args.spectre), "--spectre-revision", SPECTRE,
        "--spiders-sim", str(args.spiders_sim), "--spiders-sim-revision", SPIDERS_SIM,
        "--model", str(args.spiders_sim / "models/physical15"),
        "--artifact-manifest-sha256", MANIFEST, "--preset", "medium", "--mode", mode,
        "--output", str(directory)])
    return compiler.resolve_options(options, parser)


def benchmark_camera(camera, directory, case, samples):
    """Time only live OPD to the three intensity planes, including the fitted MTF."""
    import resource
    from astropy.io import fits
    import jax.numpy as jnp

    def read(key):
        return np.asarray(fits.getdata(directory / case[key]), dtype=np.float64)

    inputs = dict(dm_opd=jnp.asarray(read("dm_opd")))
    if "entrance_opd" in case:
        inputs.update(atmosphere=jnp.asarray(read("entrance_opd")),
                      atmosphere_amplitude=jnp.asarray(read("entrance_attenuation")))

    def step():
        env = camera.envelopes(**inputs)
        reference = env["only"].at[1:].set(0.0)
        # As in Spiders.image, without returning extra complex path fields.
        return tuple(np.asarray(camera.tier.blur(camera.tier.intensity(e)))
                     for e in (env["open"], env["closed"], reference))

    for actual, name in zip(step(), ("fringed", "unfringed", "reference"), strict=True):
        np.testing.assert_allclose(actual, read(name), rtol=1e-10, atol=1e-22)
    times = []
    for _ in range(samples):
        start = time.perf_counter()
        step()
        times.append((time.perf_counter() - start) * 1000)
    tracemalloc.start()
    step()
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(f"{camera.mode} upstream {actual.dtype} samples={samples} median_ms={np.median(times):.4f} "
          f"p95_ms={np.percentile(times, 95):.4f} traced_peak_bytes={peak} "
          f"process_peak_rss_bytes={rss if sys.platform == 'darwin' else rss * 1024}", flush=True)


def compare_products(args, directory, mode, spiders_sim):
    import jax
    import yaml

    options = export_options(args, directory, mode)
    compiler.verify_sources(options)
    start = time.perf_counter()
    camera = spiders_sim.Spiders(options.model, preset="medium", mode=mode)
    print(f"{mode} upstream constructor_s={time.perf_counter() - start:.4f}", flush=True)
    cases = compiler.write_references(camera, directory, include_fields=False)
    (directory / "references.yaml").write_text(yaml.safe_dump(cases))
    benchmark_camera(camera, directory, cases[-1], args.samples)
    del camera
    jax.clear_caches()
    gc.collect()
    start = time.perf_counter()
    compiler.export(options)
    print(f"{mode} cold_export_s={time.perf_counter() - start:.4f}", flush=True)
    jax.clear_caches()
    gc.collect()
    subprocess.run(["julia", "--startup-file=no", "--threads=1", f"--project={args.julia_project}",
                    str(TOOLS / "check_external_products.jl"), str(directory), mode, str(args.samples)],
                   check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("selector", choices=("presets", "products", "all"))
    parser.add_argument("--spectre", type=Path, required=True)
    parser.add_argument("--spiders-sim", type=Path, required=True)
    parser.add_argument("--julia-project", type=Path, default=TOOLS.parent / "test/proper")
    parser.add_argument("--samples", type=compiler.positive_int, default=20)
    args = parser.parse_args()
    products = args.selector != "presets"
    os.environ.update(JAX_PLATFORMS="cpu", JAX_PLATFORM_NAME="cpu", CUDA_VISIBLE_DEVICES="",
                      JULIA_PKG_OFFLINE="true")
    sys.dont_write_bytecode = True
    try:
        check_checkout(args.spectre, "spectre", SPECTRE, products)
        check_checkout(args.spiders_sim, "spiders_sim", SPIDERS_SIM, products)
        if products:
            if not (args.julia_project / "Project.toml").is_file():
                parser.error(f"Missing Julia project in {args.julia_project}")
            compiler.verify_sources(export_options(args, Path("."), "source"))
        sys.path[:0] = [str(args.spectre / "src"), str(args.spiders_sim / "src")]
        import spectre
        import spiders_sim
        import jax
        for module, root in ((spectre, args.spectre), (spiders_sim, args.spiders_sim)):
            if not Path(module.__file__).resolve().is_relative_to((root / "src").resolve()):
                parser.error(f"{module.__name__} was loaded from outside {root}")
        print(f"SPECTRE {SPECTRE}, spiders-sim {SPIDERS_SIM}, Python {sys.version.split()[0]}, "
              f"JAX {jax.__version__} {jax.default_backend()}", flush=True)
        if args.selector != "products":
            check_presets(spiders_sim.PRESETS)
            print("Matched presets", sorted(spiders_sim.PRESETS), flush=True)
        if products:
            for mode in ("source", "sky"):
                with tempfile.TemporaryDirectory(prefix="aos-optics-") as folder:
                    compare_products(args, Path(folder), mode, spiders_sim)
    except (ValueError, ImportError, OSError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
