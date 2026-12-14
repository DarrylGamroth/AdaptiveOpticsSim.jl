# Midpoint sampling in a clocked optical replay

This follows the [fixed-command quadrature study](../2026-12-14-sampling-validation/README.md).
Here the actual source graph advances the atmosphere, evaluates a measured
mirror and supplies the pupil and DM planes to both detector paths.
The plant is the fitted broadband SPIDERS main beam without ghosts, with
its nominal LLOWFS arm. Only the source cadence and the time at which each
moving screen is evaluated change. The optics, 10 ms exposure duration,
SCC chopping, detectors and wind realization are fixed.

## Timing and numerical checks

In both runs the source clock marks the start of each submitted interval.
The end rule uses 1, 2, …, 10 ms. The midpoint rule uses 1, 3, 5, 7 and
9 ms with equal 2 ms weights. The moving screen advances to the end of
the interval in both cases. At preparation the midpoint renderer adds
vΔt/(2δ) to each layer's footprint, where δ is its native screen pitch.
This preserves the angular displacement of the source and any padding
offset. The computation of detector charge still integrates intensities.

The input u at actuator 100 is zero initially, +0.01 at 4 ms and −0.015
at 10 ms. Actuator 200 receives −2u. Every sample checks the applied
mirror plane in the source and all three receiving branches. The change
at 4 ms applies to the 5 ms midpoint and the one at 10 ms first applies
to the 11 ms midpoint. Both cameras emit once per completed exposure.
Their timestamps are 0 and 10 ms, with 10 ms duration. The SCC produces
one fringed and one unfringed image. Reset in the middle of the next
exposure discards the partial sum and reproduces both pairs exactly.
Commands can change at 2 ms boundaries in the five-sample run. A command
arriving between those boundaries must wait for the next source update.

The two-cadence test compares each midpoint pupil with the independently
advanced odd 1 ms endpoint states. CPU and CUDA detector comparisons use
the same host source, as in the clocked HIL adapter. Separate source tests
exercise captured device-side atmospheric motion against ordinary motion
on the same device. There is no assertion of identical random screens
between CPU and GPU generators.

The source regression initially failed because the old node rejected
`sample_at`. With the new implementation all 185 spatial AO assertions
passed. The CPU and CUDA layered graph checks also passed all 126
assertions, including complex fields at matched odd epochs with layers at
0, 4.5 and 10 km, with and without low-frequency completion. The clocked
test passed 716 assertions. The trace run passed ten preparation checks.
The sampling and configuration details are in the
[runtime guide](../../../../docs/runtime-dataflow.md).

| Comparison | Max relative image difference | Max fractional flux difference |
| --- | ---: | ---: |
| Ten endpoints, CUDA vs CPU | 5.30 × 10⁻⁶ | 2.84 × 10⁻⁶ |
| Five midpoints, CUDA vs CPU | 5.33 × 10⁻⁶ | 2.84 × 10⁻⁶ |
| Five midpoints vs ten endpoints on CPU | 0.518% | 0.0685% |

These are maxima over four detector frames on a two-exposure command
trajectory. The largest [image change](quadrature.csv) was on the
fringed SCC. The largest flux change was on the unfringed SCC. The
[device comparison](parity.csv) measures the error of evaluating the same
rule on different backends. Comparing two integration rules is a separate
question. In the earlier 32-exposure, zero-command study, the five
midpoints differed by 0.259% from a 40-midpoint reference in the selected
rolling fringe signal, compared with 1.88% for ten endpoints. Those numbers
describe a different observable and trajectory. Neither experiment
establishes absolute contrast or closed-loop performance.

## Warmed CUDA exposure times

| Rule | Source period | Median | p95 | Fringed median | Unfringed median | Host / device bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ten endpoints | 1 ms | 55.84 ms | 57.51 ms | 56.14 ms | 54.74 ms | 0 / 0 |
| Five midpoints | 2 ms | 27.99 ms | 28.87 ms | 28.24 ms | 27.50 ms | 0 / 0 |

The five-sample run was 1.995× faster by median. Both exceed 10 ms of wall
time per 10 ms of simulated exposure. The benchmark includes the host
source, native command copies, pupil staging, both optical paths, detector
integration and completion callbacks. It excludes frame readback, RTC,
transport and pacing. Each run uses a fixed nonzero command and its own
evolving source. The comparison uses 16 warm-up exposures including one
block through the allocation counter, followed by eight blocks of eight
exposures per rule with alternating first position. All 16 timed blocks
required zero host and device bytes. See the [timings](timings.csv) and
[128 individual samples](samples.csv).

The first measurement attempt included the first invocation of the timing
function and reported 729,232 host bytes. With the callback type explicit
a diagnostic measured 3,616 host bytes on the first counter block and zero
on subsequent blocks. The paired results exclude warm-up. No device
allocation was observed in those counter blocks.

## Validation environment

The review started on local `main` in
`/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl` at `d762a58a` and
the sibling `adaptive-optics-simulations` at `5492cc1`. It committed the
pending pilot removal, optical runtime, benchmark and calibration work
through `83071f8a` and `a436b3f` respectively. The unrelated CAL2
documents and revolt-copper RTC files were left untouched. This experiment
uses the subsequent AOS working tree and the existing broadband main-beam
program. Its clock changes are local to the prepared graphs. Installed
applications, their recipes, calibrations and default endpoint behavior
are unchanged.

Julia 1.13.5, one Julia thread, one BLAS thread and one FFT provider thread.
The project excludes the Julia 1.10 LTS line. The machine used a GeForce
RTX 3080 with driver 620.70.06, CUDA.jl 6.6.0, Proper 0.4.6, PipeWireAORTC
0.9.0, AdaptiveOpticsSimPipeWireHIL 0.6.1 and AdaptiveOpticsCalibration
0.18.1. The local benchmark project was resolved offline with the AOS
source checkout and registered instrument dependencies. No services
were started.

## CUDA capture

A separate Nsight Systems 2026.3.2 trace recorded two complete warmed
exposures per rule. All 16,844 kernels had both graph identifiers and a
correlation to a graph launch inside the owning exposure. No kernel was
submitted outside capture. CUDA.jl reported the expected profiler library
path warnings during tracing. The unprofiled runs supplied the timings.

| Rule | Graph launches per exposure | Kernels per exposure |
| --- | ---: | ---: |
| Ten endpoints | 77 | 5,611 |
| Five midpoints | 42 | 2,811 |

Both phases gave the same counts. Each supplied pupil runs several
captured graphs. These are multiple submissions per exposure. The
[trace totals](capture.csv) cover the warm optical work, including
accumulation and detector conversion. The new checker mode allows
multiple submissions only for clocked exposure traces. The ordinary
single-graph capture gate remains in place.

## Reproduction

Set `PIPEWIREAO_PREFIX` to the local PipeWireAO installation. Prepare
the main-beam model in the simulations checkout as described in the
[earlier study](../2026-12-14-sampling-validation/README.md). From the
AOS checkout, use a fresh benchmark environment with the dependencies
from `benchmarks/cuda/instruments/Project.toml` and AOS developed locally.

```sh
export OPENBLAS_NUM_THREADS=1
sim=../adaptive-optics-simulations
bench=benchmarks/cuda/instruments
envdir="$bench"
out=$(mktemp -d)
julia --startup-file=no -t1 --project="$envdir" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no -t1 --project="$envdir" test/spatial_ao_residual_gpu.jl cuda
julia --startup-file=no -t1 --project="$envdir" -e '
    using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Atmospheres
    using AdaptiveOpticsSim.Backends, Test, LinearAlgebra, CUDA
    CUDA.allowscalar(false)
    Backends.set_fft_provider_threads!(1)
    include("test/layered_fresnel.jl")
    layered_graph_checks(Array)
    layered_graph_checks(CUDA.CuArray)'
julia --startup-file=no -t1 --project="$envdir" "$bench/clocked_exposures.jl" cuda "$sim"
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=stop \
    --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
    --output="$out/clocked" julia --startup-file=no -t1 --project="$envdir" \
    "$bench/clocked_exposures.jl" cuda "$sim" trace
python3 benchmarks/check_cuda_capture.py --exposures "$out/clocked.sqlite"
```
