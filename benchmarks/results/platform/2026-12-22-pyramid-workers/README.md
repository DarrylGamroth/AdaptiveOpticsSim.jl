# Parallel CPU Pyramid modulation

[Issue 468](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/468)
extends the [point experiment](../2026-12-22-gpi2-pupils/README.md#cpu-parallelism)
to prepared optical products. See the [usage example](../../../../docs/extension-guide.md#parallel-cpu-pyramid-modulation).
The default remains one modulation worker.

## Full GPI2 simulation

Eight modulation workers reduced median frame time by 55% relative to
one worker and by 17% relative to eight FFTW threads. Four workers used
less than half the additional scratch of eight and still beat the FFTW
comparison on each seed. Choose according to the available cores and memory.

| Workers | FFTW threads | Median ms | Range ms | p95 ms | Max ms | Extra arrays MiB | Prepared stage MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 72.09 | 71.84–72.62 | 74.38 | 91.70 | 0 | 19.07 |
| 1 | 8 | 39.14 | 38.45–39.59 | 41.24 | 60.36 | 0 | 18.84 |
| 4 | 1 | 36.91 | 36.53–37.30 | 39.76 | 44.05 | 32.34 | 51.42 |
| 8 | 1 | 32.49 | 32.09–33.18 | 37.27 | 48.81 | 75.47 | 94.55 |

BLAS used one thread throughout. Eight FFTW threads also select the
ordinary separable path instead of the tiled CPU path. That row measures
the complete configuration change.

Each configuration ran four unpaced 128-frame trajectories. The table pools
448 frames per configuration after discarding 16 warmup frames per trajectory.
The range spans the four per-seed medians. The 95th percentile is empirical.
[Individual frames](frames.csv) include warmup. [Per-seed results](summary.csv)
include memory and command checks. Configurations rotated by one position
between seeds. There was no concurrent benchmark on CPUs 8–15. Other work
on this shared machine can affect frequency and memory bandwidth.

Timing starts before the optical plant, includes noisy detection, pixel
processing, reconstruction, controller and constraint feedback and stops
after command adoption. It excludes planning, calibration, diagnostics,
external transport and pacing. No configuration meets the 0.5 ms simulated
period. These are offline throughput measurements.

### Why the addition order matters

The first implementation summed contiguous ranges independently. For seed 1
with eight workers the mean residual shifted by just 0.088 nm while one
command history changed by 12.8% in relative L2. We discarded that approach.
Small rounding changes can affect digitization and subsequent feedback.
Workers now propagate one point each, then the caller adds their intensities
in serial point order. The final group can have fewer points. Independent
FFT algorithms can still have different rounding on another system.

### Closed-loop checks

A fresh calibration at 240² retained 1,444 of 1,509 modes using the
[existing acquisition procedure](../2026-12-22-gpi2-pupils/acquire.jl).
All trials used that same bundle, the production 960² propagation grid,
24 tilts at 3 λ/D, 11,104 measurements and the original command limits and delay.
For seeds 1, 11, 21 and 31 the driver freezes one native atmosphere screen
per seed and restores it before the first step of each configuration. The
incident RMS trace must agree exactly. Wavefront error is the mean of
piston-removed spatial RMS OPD over frames 65–128 on the native pupil.
The earlier pupil study resampled a 480² screen, so compare trials within
this experiment. The command metric takes the largest relative L2 difference
across mirror histories, using every command at all 128 steps.

For both four and eight workers the residual RMS at every step, every
mirror command and the count of active constraint entries matched serial
execution across all 512 frames. The mean residual was 54.87 nm in all
three cases. Eight FFTW threads gave 54.68 nm, with a largest per-step
difference of 2.13 nm and a maximum relative command difference of 24.45%.
The trajectories are short and the mirror and camera models provisional.
The comparison checks numerical agreement for these inputs. A small change
in average residual does not establish better correction.

### Memory

The additional arrays for one centered helper occupy 11,304,960 bytes.
They comprise one 960² complex Float32 plane, one 960² real plane and a
960 × 32 complex FFT tile. The phase, mask and modulation table are shared.
The budget applies separately to each prepared stage. Julia's
`Base.summarysize` estimates retained Julia objects including the prepared
inputs and outputs. It excludes native FFTW memory and thread stacks.
The allocation check repeats the warmed Pyramid node alone 32 times after
each trajectory.

All single-thread FFTW configurations allocated zero Julia bytes across
32 node calls. The eight-thread FFTW comparison allocated 10,911,744 bytes
over 32 calls. These counts exclude other nodes and native allocations.

[Separate processes](memory.csv) exercised a second geometry with a 256²
pupil, 1024² FFT and 15 points. After a smaller warmup and one exposure,
[the memory check](memory.jl) sampled Linux resident memory before and after
64 graph steps with collection at both boundaries. The increases were 28,
36 and 652 KiB for one, four and eight workers. Absolute process memory
includes compilation, native libraries and runtime caches. The 64 steps
allocated zero Julia bytes in all cases. All tracked intensity arrays
became collectible after dropping the graph, and the last output matched
both the first and a separate serial graph exactly. This short check cannot
establish a long-term bound on native memory.

## Reproduction

Run from the AOS root with sibling adaptive-optics-simulations at `9dbe9972`,
General and DarrylGamrothRegistry. The starting AOS revision was `96cefa6c`.
The replay used the changes here with AOS 0.4.14, AOC 0.18.9, FFTW.jl
1.10.0, Proper 0.4.7, PipeWireAORTC 0.10.1, HIL 0.6.2, FilterGraphs 0.12.1 and
PipeWireAO_jll 4.0.13+0. A later change deferred SIGINT during exceptional
cleanup only. The host was a Ryzen 9 9950X3D, SMT enabled, one NUMA node,
Linux 6.12.122+deb13-amd64, powersave governor, Julia 1.13.5. The project
requires Julia 1.13 and excludes LTS 1.10.14. No GPU, live service or
physical hardware was used.

```bash
set -eu
export CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' HIP_VISIBLE_DEVICES=''
export OPENBLAS_NUM_THREADS=1 OPENBLAS_MAIN_FREE=1 JULIA_KA_CPU_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=8,0
work=$(mktemp -d)
sim=$(realpath ../adaptive-optics-simulations)
root=benchmarks/results/platform
dir=$root/2026-12-22-pyramid-workers
mkdir "$work/env"
cp "$sim/gpi2/Project.toml" "$work/env/"
j=(taskset -c 8-15 julia --startup-file=no --project="$work/env")
"${j[@]}" -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate(); Pkg.status()'
export PIPEWIREAO_PREFIX=$("${j[@]}" -e 'using PipeWireAO_jll; print(PipeWireAO_jll.artifact_dir)')
profiles="$sim/gpi2/profiles/simulator"
"${j[@]}" "$sim/tools/build.jl" "$sim/gpi2" "$work/app" "$profiles/profile.yaml" \
    --host "$profiles/host.cpu.example.yaml"
args=("$sim" "$work/app" "$work/out" 240)
"${j[@]}" "$root/2026-12-22-gpi2-pupils/acquire.jl" "${args[@]}"
"${j[@]}" "$dir/replay.jl" "${args[@]}"
for k in 1 4 8; do "${j[@]}" "$dir/memory.jl" "$k"; done
```
