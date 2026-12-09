# Matched Copper optical benchmark

This compares AOS and pinned revisions of OOPAO and SPECULA on the
Copper 240/96 optical workload. It measures completed photon-rate production;
detector noise, atmospheric propagation, DM runtime and RTC are excluded.
Slopes and the complete 277-column optical calibration response use a shared
readout on the saved physical photon rates. They do not validate each external
package's native slope or calibration APIs.

## Sources and isolation

`python prepare_sources.py --root /path/to/isolated/sources` fetches the exact
commits in `sources.json` into missing directories and verifies existing ones.
`--verify-only` works offline. It never resets an existing checkout or follows
an unpinned branch. Existing checkouts must be at the pinned revision and
completely clean, including untracked files. Source acquisition and dependency installation are setup;
they do not occur in a timing sample. Existing user checkouts are not modified.
Record package locks, source revisions, dirty state and hashes with each run.

A benchmark should recreate pinned checkouts when needed, then reuse verified
ones. A normal run should not silently clone or update latest upstream.

## Physical contract

`fixture.jl` generates a shared binary pupil, seventeen OPD probes, and the
provisional Copper Gaussian277 OPD basis. Every engine receives those exact
arrays. Parameters are 1.22 m, 550 nm, nominal5lambda/D circular modulation,
96 points, pupil240, pupil-image30, separation2, edge1, FFT512 and output64.
All runtime optical arrays and transforms use Float32/ComplexF32. The common
endpoint tilt convention samples nominal5*240/239lambda/D on a D/N physical
pixel pitch; this is reported rather than silently correcting one engine.

SPECULA's native padding guard, circular stop and prism orientation differ
from this prescription. `specula_adapter.py` explicitly changes these cold
choices while retaining native propagation and lifecycle. Preserve an
unmodified native diagnostic separately. This comparison is of engines under
a common prescription, not proof of identical native defaults.

The matching adapter uses SPECULA's centered focal-plane mask construction.
By default it evaluates the cold prism exponential in Float64 before rounding
to the runtime complex storage and applying the native field stop and pupil
centering ramp. Use `--native-prism` with `run_python.py` to isolate native
arithmetic under the same common prescription. Use `--native` for an
unmodified SPECULA prescription diagnostic.
Use archived harness snapshots when reproducing the
[October benchmark](../results/platform/2026-10-22-matched-copper/README.md)
or [precision rerun](../results/platform/2026-10-22-centering-precision/README.md).

`protocol.toml` freezes accuracy thresholds and timing boundaries before
numerical results. No fitted gain, flux, registration or response scaling is
allowed. Investigate and retain failed comparisons before accepting timings.

The timed input is resident OPD in the engine's native units: metres in
AOS/OOPAO, nanometres in SPECULA. Input staging is excluded; native phase
formation remains included. SPECULA's native auxiliary PSF work remains part
of its propagation, while OOPAO's optional focal-plane diagnostic is disabled.
Report that output-work difference when interpreting performance.

## Reproduce the captured campaign

The archived fixture is the comparison input. Reuse its `fixture/` directory
unchanged for validation and performance runs. `common.py` checks the saved
array metadata and checksums. For a new campaign, use the Copper declaration
from an `adaptive-optics-simulations` checkout and record its revision.

```sh
julia --project=BENCH_ENV benchmarks/matched_copper/fixture.jl INSTRUMENTS_ROOT OUTPUT_DIRECTORY
```

Use a benchmark environment with the selected AOS checkout and PipeWireAORTC.

Use one campaign root with this layout:

```text
ROOT/
  fixture/
  julia-env/Project.toml
  julia-env/Manifest.toml
  sources/oopao/
  sources/specula/
  venv/
```

Prepare and verify the pinned Python sources. The bootstrap creates only
missing checkouts; it does not fetch or alter existing ones when they exist.

```sh
ROOT=/path/to/campaign
python3.13 benchmarks/matched_copper/prepare_sources.py --root "$ROOT/sources"
python3.13 benchmarks/matched_copper/prepare_sources.py --root "$ROOT/sources" --verify-only
```

Create the isolated Python environment from the checked-in full lock. It pins
direct and transitive Python dependencies, including CuPy and the CUDA 13.4
cuBLAS runtime used by SPECULA's CUDA path. The benchmark commands set CPU
thread limits and affinity; no system-wide settings are needed.

```sh
python3.13 -m venv "$ROOT/venv"
"$ROOT/venv/bin/python" -m pip install -r benchmarks/matched_copper/requirements-frozen.txt
"$ROOT/venv/bin/python" -m pip check
```

Use the resolved Julia environment for the chosen AOS source, with CUDA
available for CUDA runs. Archive its Project and Manifest with the run.
When reusing the archived Copper fixture with a newer AOS, keep its arrays
and metadata intact and pass the exact comparison revision to the evaluator
and collector using `--aos-revision`. The fixture continues to identify
the revisions that generated the inputs.

For an AOS–SPECULA campaign, validate both prism arithmetic variants on each
backend. The frozen service-time comparison uses one CPU core and captured
CUDA execution.

```sh
PY="$ROOT/venv/bin/python"
BENCH=benchmarks/matched_copper
AOS_REVISION=$(git rev-parse HEAD)
"$PY" "$BENCH/campaign.py" --root "$ROOT" --mode validate --configs \
    aos-cpu1 specula-cpu1 specula-cpu1-native-prism \
    aos-cuda specula-cuda specula-cuda-native-prism
```

Evaluate the corresponding AOS and SPECULA pairs with `evaluate.py`.
Supply the two validation run directories with `--reference` and
`--candidate`, the fixture with `--fixture`, a fresh `--output`, and
`--aos-revision "$AOS_REVISION"`. Also check CPU/CUDA parity per engine and
prism variant with `--cpu-cuda`. Retain each report, including any failures.
Run the following after the configurations to be timed pass all 277
calibration columns and the probe gates.

```sh
"$PY" "$BENCH/campaign.py" --root "$ROOT" --mode benchmark --configs \
    aos-cpu1 specula-cpu1 aos-cuda specula-cuda
"$PY" "$BENCH/collect.py" --root "$ROOT" --output "$ROOT/collected" \
    --aos-revision "$AOS_REVISION" --configs aos-cpu1 specula-cpu1 aos-cuda specula-cuda
```

Validation and performance outputs are separate per-configuration directories
under `ROOT`; campaign logs and a JSONL execution journal are also retained.
The benchmark mode uses the warmups, sample count and round count frozen in
`protocol.toml`. Interpret timing only alongside the completed numerical checks. Failed
accuracy gates remain failures; timing collection does not turn them into a
qualification pass.

The source OPD is staged in native units before each sample: metres for AOS and
OOPAO, nanometres for SPECULA. Repository updates, input staging/unit
conversion and diagnostic copies are outside the timed section. Each native
OPD setter, phase formation and optical propagation remain inside the measured
step when required by that engine. The shared post-readout slope and
calibration evaluator is a common comparison tool. It does not qualify
OOPAO's or SPECULA's native slope estimators, native DM implementations, or a
closed-loop controller.

The campaign records whole-process peak host RSS. GPU allocator
counters describe engine-specific pools. Use per-process driver memory for a
common CUDA footprint measurement.

The [November AOS–SPECULA campaign](../results/platform/2026-11-11-specula-copper/README.md)
uses the archived Copper fixture with current library revisions.
