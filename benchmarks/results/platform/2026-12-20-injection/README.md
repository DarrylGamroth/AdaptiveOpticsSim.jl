# CAL2 signed injection sweep

**The sensor responds nearly linearly over 0.1–10 nm, but a flat reference
does not isolate the injected signal on either atmospheric pupil.** Even
without injection it asks for 132.94 and 57.38 nm RMS of correction. This
alone reduces mean 2–10 λ/D contrast by 3.22% on seed 109 and increases it
by 0.108% on seed 110. An apparent contrast improvement can therefore
coexist with poor recovery. Do not deploy this correction.

On a flat the odd gain spans 0.9970–1.0032. With atmosphere it spans
0.9283–0.9825, yet changes by at most 0.0031 across amplitudes at fixed
mode and seed. The dominant errors here are reference offsets, sensitivity
and cross-talk. The table gives worst signed-pair RMSE across four modes
and two atmospheric pupils. The last column gives the reduction in mean
2–10 λ/D contrast against no correction for SCC modes 29 and 30 only,
using the simulation-only paired reference.

| Injection (nm) | Absolute axis (nm) | Paired axis (nm) | Paired vector (nm) | SCC reduction |
|---:|---:|---:|---:|---:|
| 0.1 | 116.77 | 0.00708 | 0.0478 | 0.000326–0.000337% |
| 1 | 116.77 | 0.0708 | 0.478 | 0.0326–0.0337% |
| 3 | 116.77 | 0.213 | 1.43 | 0.292–0.303% |
| 10 | 116.80 | 0.717 | 4.80 | 3.15–3.26% |

For comparison, at 10 nm on a flat the SCC reduction is 3.69–3.79%.
Correcting modes 1 and 2 instead raises this annular mean by about 0.02%
on all three pupils with paired recovery. Check the [signed measurements](signed.csv),
[zero-injection controls](null.csv) and [per-band summaries](summary.csv)
before interpreting any one annulus.

## What the comparison measures

The [regularization study](../2026-12-18-nuisance-prior/README.md) found
that atmospheric leakage overwhelmed small signals. Here we isolate optical
response before CAL2 detector noise, pixel integration, temporal averaging
or a nuisance prior. This is a four-mode optical test. It does not qualify
the deployed controller or measure the performance of the regularized fit.

Use a flat (seed 0) and freeze step 129 of two independent GPI2 closed-loop
simulations after 128 settling steps. Seeds 109 and 110 have residuals of
54.96 and 52.67 nm RMS respectively. The upstream detector seed is the
atmospheric seed plus 1000. Add one original mirror direction downstream
of GPI2 at a time, normalized to 1 nm piston-removed RMS OPD on the pupil.
Four modes × four amplitudes × two signs × three pupils give 96 injections.
These are two atmospheric samples, insufficient for a population estimate.

The 1024² monochromatic CAL2 model operates at 1.55 µm with a 240² entrance
pupil. For each sensor, differentiate the full intensity images on a flat
with ±0.5 nm pushes. Solve jointly for four coefficients by unweighted QR.
Keep modes 1 and 2 from LLOWFS and 29 and 30 from the fringed minus
unfringed SCC measurement. The respective condition numbers are 10.04
and 34.09.

* Absolute recovery subtracts the flat reference. Paired recovery subtracts
  the same frozen atmosphere without injection. This second reference is
  available only in simulation. Both apply one full subtraction of all four
  coefficients as linear OPD, without clipping, command limits or delay.
* For injected amplitude a, odd gain is (estimate(+a) − estimate(−a))/(2a).
  The paired mean gives even error. Axis RMSE compares estimates with signed
  truth. Vector errors use Euclidean coefficient norms. The directions can
  overlap, so these norms need not equal pupil RMS. The null control measures
  the actual pupil RMS of the spurious correction.
* Compare mean intensity in [2,4), [4,6), [6,10) and [2,10) λ/D with the
  peak of a flat clear reference (only the focal obscuration removed).
  Average the two signs before dividing corrected by uncorrected contrast.
  Lower is better. Perfect removal leaves the same upstream residual.
  The zero-injection control tests how much the estimator changes that
  residual even with no signal.

### Science plane

There is no separate IFS prescription here. Retain the ZEMAX relay through
the main Lyot stop with the reference aperture closed, then focus with an
ideal f = 0.3 m lens. For incident marginal ray height y and slope u the
focus distance is 1/(1/f − u/y). Simply propagating f from this converging
beam gave a defocused image and was rejected. The clear reference places
75.73% of its energy inside λ/D. The chief ray gives −4.2674 pixels per
λ/D, checked against a two-axis tilt to half a pixel. The clear peak and
flat sensor images must repeat exactly after the sweep. This raw contrast
metric does not measure companion throughput or detection sensitivity.

## Reproduction

Local AOS main e7a51dbe and simulations 83c846f in ~/workspaces/codex.
See [initial state](ANALYSIS_PLAN.md) and [input hashes](inputs.sha256).
The four YAML files matched rtc-main simulations df6460e. The representative
commands.fits was available locally. The run used the local Ryzen 7 6800H
CPU, Julia 1.13.5 (project excludes LTS 1.10), registered AOS 0.4.12,
AOC 0.18.7, Proper 0.4.7, PipeWireAORTC 0.9.1, AdaptiveOpticsSimPipeWireHIL
0.6.2 and FFTW 1.10.0. No GPU or live RTC. The driver collects the steps
run in one persistent Julia process. Set CALDIR to the representative CAL2
bundle directory and PIPEWIREAO_PREFIX to the installed runtime.

```sh
O=benchmarks/results/platform/2026-12-20-injection
work=$(mktemp -d)
mkdir "$work/env"
sed '/AMDGPU/d;/ROCm_Runtime/d' benchmarks/results/platform/2026-12-18-atmospheric-floor/amd/Project.toml > "$work/env/Project.toml"
export JULIA_LOAD_PATH="@:@stdlib" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
julia --startup-file=no --project="$work/env" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="$work/env" "$O/check.jl"
julia --startup-file=no --project="$work/env" "$O/run.jl" ../adaptive-optics-simulations "$CALDIR" "$work/results"
python3 "$O/summarize.py" "$work/results"
```

### Offline replay on rtc for [#374](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/374)

On 2026-12-21 the clean `main` checkouts in `~/workspaces/codex/worktrees/rtc-main`
were AOS `06fdbaaf` and simulations `df6460e`. All 38 bundle files passed
`cal2.sha256`, and the five [sweep inputs](inputs.sha256) matched. The
Ryzen 9 9950X3D ran Julia 1.13.5 on CPU 14 with one Julia, BLAS and FFTW
thread. Both environments used the Proper, PipeWireAORTC, HIL and FFTW
versions listed above. No GPU or live RTC service participated.

The [rtc replay](rtc/) with AOS 0.4.12 and AOC 0.18.7 reproduced the
qualitative result. A flat reference still asks for a large correction
with no injection. The magnitude depends on the frozen upstream residual.
The contrast changes below use the same uncorrected pupil in each ratio
and the 2–10 λ/D annulus. The paired column averages signs at 10 nm and
shows the range across SCC modes 29 and 30.

| Seed | Step 129 RMS (nm) | Clipped entries at step 128 | Zero-input correction RMS (nm) | Zero-input contrast change | Paired contrast change |
|---:|---:|---:|---:|---:|---:|
| 109 | 54.31 | 34 | 146.20 | −4.395% | −3.29% to −3.21% |
| 110 | 52.67 | 10 | 57.38 | +0.108% | −3.25% to −3.15% |

Clips count woofer, tweeter and tip-tilt command entries before application
at the next step. See the [109](rtc/seed-109/fast-loop.csv) and
[110](rtc/seed-110/fast-loop.csv) traces, [zero controls](rtc/null.csv)
and [signed-pair summaries](rtc/summary.csv).

Compared with the original 6800H run, incident RMS differed by at most
2.3 × 10⁻¹³ nm over both traces. Seed 110's corrected RMS stayed within
2.2 × 10⁻⁶ nm. For seed 109 the recorded detector mean first differed at
step 24 and clip counts at step 26. Final residual RMS fell from 54.96
to 54.31 nm. The maximum absolute change in the recovered injected
coefficient was 15.57 nm with a flat reference and 0.272 nm with a paired
reference (rounded up). On the flat pupil it was below 9 × 10⁻⁹ nm.
These traces do not establish the cause of the divergence. Reusing the
same seed across hosts does not guarantee the same corrected pupil.

Both package pairs passed all eight checks in `check.jl`. With AOS 0.4.13
from the checkout and registered AOC 0.18.8, all six CSV files matched
the rtc baseline byte for byte, including 384 signed rows, 12 zero controls
and 192 summaries. Only the two package entries changed in the resolved
dependency set. This validates the replay for these inputs. The two frozen
pupils cannot establish whether a causal reference improves contrast on
independent sequences.

To repeat the comparison with cached packages, start with the scratch
project and thread settings above, before instantiation. The script pins the
registered versions so it also works after the checkout changes. The actual
run used `Pkg.develop(path=pwd())` for AOS 0.4.13 at 06fdbaaf, whose
Project.toml, src and ext match release 31bace06. Omit offline mode when
populating an empty cache. Use a fresh output directory for each run.

```sh
set -e
export JULIA_PKG_OFFLINE=true PIPEWIREAO_PREFIX="$HOME/.local"
mkdir "$work/current"
sed -i '/^\[compat\]/,$ {
  s/^AdaptiveOpticsSim = .*/AdaptiveOpticsSim = "=0.4.12"/
  s/^AdaptiveOpticsCalibration = .*/AdaptiveOpticsCalibration = "=0.18.7"/
  s/^PipeWireAORTC = .*/PipeWireAORTC = "=0.9.1"/
}' "$work/env/Project.toml"
sed 's/=0\.4\.12/=0.4.13/;s/=0\.18\.7/=0.18.8/' "$work/env/Project.toml" > "$work/current/Project.toml"
for env in env current; do
    project="$work/$env"
    out="$work/results-$env"
    taskset -c 14 julia --startup-file=no --project="$project" -e 'using Pkg; Pkg.instantiate(; update_registry=false)'
    taskset -c 14 julia --startup-file=no --project="$project" "$O/check.jl"
    taskset -c 14 julia --startup-file=no --project="$project" "$O/run.jl" ../adaptive-optics-simulations "$CALDIR" "$out"
    python3 "$O/summarize.py" "$out"
done
diff -rq "$work/results-env" "$work/results-current"
```
