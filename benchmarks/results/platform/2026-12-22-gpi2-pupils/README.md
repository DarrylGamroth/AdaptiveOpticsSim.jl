# GPI2 closed-loop sensitivity to pupil sampling

[Issue 466](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/466)
changes the number of samples across the entrance pupil. In the earlier
[padding comparison](../2026-12-22-gpi2-loop/README.md) the pupil stayed at
240². Here the three propagation grids are 960², 1440² and 1920². Each
reimaged pupil still spans 60 detector pixels. The 240² illuminated detector,
two transport rows, 24 modulation positions at 3 λ/D and 0.5 ms simulated
period are common to all runs.

## Closed-loop result

Keep 240² as the routine setting. Increasing the sampling did not improve
closed-loop correction on these four trajectories. A finer pupil is useful
for checking sensitivity to optical sampling. A smaller residual reported
on a coarse pupil can partly reflect the spatial structure that it misses.

| Pupil | RMS on own pupil (nm) | RMS on common 480² pupil (nm) | Paired change vs 240² (nm) | Range of changes by seed (nm) |
| --- | ---: | ---: | ---: | ---: |
| 240² | 52.09 | 54.90 | 0 | 0 |
| 360² | 53.85 | 55.41 | +0.51 | +0.06 to +1.81 |
| 480² | 55.66 | 55.66 | +0.76 | +0.06 to +1.87 |

Each row averages four equal-length trajectories. Seed 1 explains most of
the difference. The other three 360² runs were within 0.10 nm of 240².
All twelve held-out static checks ended below 0.20 nm. The 480² model
slightly improved the static focus residual, from 0.155 to 0.149 nm, with
no consistent improvement across all four shapes.

In an [extra 480² run](repeat-480.csv) with identical input hashes, one seed changed by
0.108 nm and another by 0.007 nm in mean residual. The other two agreed
at the reported precision. Small per-seed differences should be treated
with caution. The common pupil provides a numerical reference. The fixed magnitude,
short trajectories, provisional mirror and camera models and single
atmosphere profile limit this result. It provides no general error bound
for other turbulence profiles, stellar fluxes or higher-order signals.
The simulation settings, feedback law and published calibration are unchanged.

## Independent calibration

| Pupil | Samples per detector pixel | Rank of 1,509 | Relative inverse residual | Acquisition and fit (s) |
| --- | ---: | ---: | ---: | ---: |
| 240² | 4 | 1,444 | 5.07% | 136.9 |
| 360² | 6 | 1,446 | 4.84% | 250.9 |
| 480² | 8 | 1,444 | 5.05% | 489.4 |

The [acquisition](acquire.jl) uses the shared application calibration
procedure. It recomputes the illuminated support, the woofer fit to tip and
tilt, reference pixels and mode RMS for each pupil. All 1,509 columns use
signed ±20 nm probes on the deterministic calibration graph. The raw UInt16
image goes through the instrument pixel calibration and previous-frame
normalization. Each matrix has 11,104 rows. AOC applies the same 0.05
relative TSVD cutoff to the pupil-RMS-weighted response.

The eight acquisition workers each own a plant, controller and scratch.
Each block begins with the same signed pair and verifies exact agreement on
its flat response, first response column and mode RMS. Repeated columns are
discarded before assembly in command order. The times include preparation,
the fit and bundle output. They include different compilation costs and some
overlap with other verification work. Use them as run costs only.

[Receipt checks](calibrations.csv) compare the recipe apart from sampling,
verify the unchanged controller graph, require three distinct prescription
and interaction hashes, and recompute ‖D R D − D‖F / ‖D‖F from the saved
FITS matrices. This measures the inverse on the acquired response.
[Qualification](qualification.csv) separately exercises held-out tip/tilt,
focus, astigmatism and mixed OPD, and a noisy 48-step native atmospheric
loop including dark rejection and recovery. Static results average the last
eight steps. Native screens depend on resolution even for a common RNG seed,
so those native runs cannot rank the three models.

## Paired disturbances and scoring

[Paired replay](paired.jl) uses seeds 1, 11, 21 and 31 for the nominal
one-layer frozen-flow model (r₀ = 0.16 m at 500 nm, L₀ = 25 m, wind
10 m/s). The detector retains its configured seed. The 480² reference
produces a periodic 1440² phase screen spanning three telescope diameters.
One Float32 realization per seed is held in memory and checked by SHA-256.
Each plant receives the same screen sampled at its cell centers using
bilinear interpolation, then advances its own frozen flow. This includes
the effects of sampling and interpolation on the simulated measurements.
Regenerating the same seed in separate processes gave slightly different
Float32 realizations in a preliminary run, so only runs sharing the frozen
arrays enter the comparison.

Each calibrated controller drives the production graph with camera noise,
one-frame command adoption and constraint feedback. The score uses a second
480² production graph. It replays the same command history through the
atmosphere, woofer, tweeter, second-order tip/tilt response and OPD
composition before the Pyramid. It adopts each new command after scoring
that exposure. On the 480² run all five OPD outputs must match the full
graph exactly at every step. No ideal commands or fitted phase estimates
enter the score.

[Per-seed results](paired.csv) report the mean and 95th percentile of
piston-removed spatial RMS OPD over frames 65–128, after discarding 32 ms
of model time. The native column uses each model's own pupil. The paired
delta is relative to 240² on the common pupil. Constraint entries count
nonzero mirror feedback elements over all 128 frames. They are neither
counts of rejected frames nor unique actuators. Command limits and frame
sequences are checked throughout.

## CPU parallelism

Median complete frame including control, in milliseconds. The first four
columns of timings use one BLAS thread. The final column combines the
fastest FFT setting with the BLAS count selected on controller time.

| Pupil | FFTW 1 | FFTW 2 | FFTW 4 | FFTW 8 | Selected FFTW / BLAS counts | Combined (ms) |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| 240² | 67.46 | 72.73 | 43.81 | 36.66 | 8 / 8 | 57.80 |
| 360² | 174.86 | 147.53 | 108.75 | 85.34 | 8 / 1 | 84.15 |
| 480² | 346.97 | 334.71 | 240.65 | 177.85 | 8 / 4 | 193.37 |

Start with eight FFTW threads and one BLAS thread on this host when the
simulator has all eight cores. This cut loop time by 46–51% versus the
first baseline. The repeated single-thread measurements were 66.60,
167.17 and 346.28 ms. The controller took roughly 2 ms, so optimizing its
time in isolation could select a slower overall configuration. FFTW-only
sweeps reproduced baseline residual RMS at every recorded step. Across
all thread settings the largest difference was below 0.00002 nm. None of
these configurations reaches the 0.5 ms model period.

[Thread sweeps](threads.csv) time unpaced complete noisy loops after six
warmup frames, reporting the median and empirical 95th percentile of 12
samples. These short trials characterize throughput. Their tails cannot
establish a real-time deadline. The timer starts before the optical plant
and stops after controller processing, constraint feedback and command
adoption. Diagnostics, planning, live transport and wall-clock pacing are
outside the measurement. These timings ran after calibration and accuracy
checks, with no other benchmark using the housekeeping CPUs.

For each resolution, [the driver](threads.jl) builds a fresh graph after
setting FFTW and BLAS thread counts. It sweeps each provider separately,
chooses the lowest loop median for FFTW and the lowest controller median
for BLAS, tries those counts together, and repeats the baseline. Each
trial starts from the same configured seed. The last two columns report
the maximum absolute change in residual RMS across the 18 frames relative
to that resolution's baseline, and the count of nonzero constraint entries.
FFTW counts above one switch the Pyramid from tiled single-thread FFTs
to the regular separable path. The measurements include that change.

[Point parallelism](tilts.jl) is a separate Pyramid operator experiment.
One-thread FFTW plans and a private workspace per worker preserve the
tiled kernel. A shared pupil phase feeds equal ranges of the 24 tilts.
Each worker integrates its partial intensity onto detector pixels before
the fixed-order sum. This uses linearity of binning and changes Float32
summation order. The script checks flat and sinusoidal inputs against the
normal node after poisoning destinations. It then rotates worker counts
over eight repetitions of the held ripple. The [measurements](points.csv)
include phase formation, task dispatch, propagation, binning and reduction.
No controller, camera noise or other plant nodes are timed in that test.

| Pupil | Ordinary node (ms) | 2 workers (ms) | 4 workers (ms) | 8 workers (ms) | Speedup at 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 240² | 63.59 | 35.38 | 23.94 | 23.34 | 2.72× |
| 360² | 168.63 | 109.19 | 70.63 | 66.99 | 2.52× |
| 480² | 341.96 | 208.49 | 141.97 | 129.75 | 2.64× |

Maximum relative photon-rate L2 difference was below 1.62 × 10⁻⁷. The
four-worker result captured most of the speedup. This prototype retains
independent prepared optics per worker, creates tasks per exposure and
only covers the tested single-source rate product. Before integrating it,
measure scratch capacity, allocations and whole-loop behavior with
persistent workers and test other modulation counts and geometries.
Neither parallel approach changes a simulator default in this study.

## Reproduction

This offline CPU study used Julia 1.13.5 on a Ryzen 9 9950X3D, CPUs 8–15,
with AOS 0.4.14 (f5b5718a), AOC 0.18.9, PipeWireAORTC 0.10.1, HIL 0.6.2,
FFTW.jl 1.10.0, FilterGraphs 0.12.1 and PipeWireAO 4.0.13. The export
used adaptive-optics-simulations 792be624. The subsequent
[organization change](https://github.com/DarrylGamroth/adaptive-optics-simulations/pull/85)
at 9dbe9972 produced byte-identical routine graphs, simulation configuration
and definition. Neither the archived calibration nor an installed service
is used. No GPU or physical hardware was exercised.

Use General and DarrylGamrothRegistry. Run from the AOS root with sibling
simulations sources and at least 3 GiB of scratch space plus package caches.
Use a fresh directory, keep other benchmarking off the host and check the
resolved versions. The export's host profile supplies metadata only.
The benchmark never starts the managed services. The benchmark copies the
modal tools to temporary storage to redirect the native parser prefix and
to split signed measurements at the acquisition call. One Julia thread
selects the unmodified serial acquisition routine.

```bash
set -eu
export CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' HIP_VISIBLE_DEVICES=''
export OPENBLAS_NUM_THREADS=1 OPENBLAS_MAIN_FREE=1 JULIA_KA_CPU_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
work=$(mktemp -d)
sim=$(realpath ../adaptive-optics-simulations)
dir=benchmarks/results/platform/2026-12-22-gpi2-pupils
mkdir "$work/env"
cp "$sim/gpi2/Project.toml" "$work/env/"
j=(taskset -c 8-15 julia --startup-file=no --project="$work/env")
"${j[@]}" -e 'using Pkg; Pkg.instantiate(); Pkg.status()'
export PIPEWIREAO_PREFIX=$("${j[@]}" -e 'using PipeWireAO_jll; print(PipeWireAO_jll.artifact_dir)')
profiles="$sim/gpi2/profiles/simulator"
"${j[@]}" "$sim/tools/build.jl" "$sim/gpi2" "$work/app" "$profiles/profile.yaml" \
    --host "$profiles/host.cpu.example.yaml"
args=("$sim" "$work/app" "$work/out" 240 360 480)
JULIA_NUM_THREADS=8,0 "${j[@]}" "$dir/acquire.jl" "${args[@]}"
"${j[@]}" "$dir/validate.jl" "${args[@]}"
JULIA_NUM_THREADS=4,0 "${j[@]}" "$dir/paired.jl" "${args[@]}"
"${j[@]}" "$dir/collect.jl" "$work/out"
JULIA_NUM_THREADS=8,0 "${j[@]}" "$dir/paired.jl" "$sim" "$work/app" "$work/out" 480
JULIA_NUM_THREADS=8,0 "${j[@]}" "$dir/threads.jl" "${args[@]}"
JULIA_NUM_THREADS=8,0 "${j[@]}" "$dir/tilts.jl" "${args[@]}"
```
