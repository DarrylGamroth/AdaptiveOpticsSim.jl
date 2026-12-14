# Removing full-field passes at FFT boundaries

Two changes apply to prepared device propagation. Neither depends on
the fitted SPIDERS prescription.

* When a live optical path difference (OPD) follows a prepared scalar
  propagation, the last FFT join interpolates at the centered coordinate,
  writes the retained OPD in metres and applies the phase to the field.
  The outgoing normalization, phase and fixed surfaces still come first.
  The CPU reference and screens without a preceding transform use the
  separate operations.
* For compiled paths, the existing reduction finishes P = Σ|E|². The next
  FFT pack reads E / √P before the sampled transmission, edge and phase.
  A dark field stays zero. A checkpoint that needs the normalized field
  still gets it. The terminal resampling rules are unchanged.

## Work removed

| Per sample on the fitted grids | Separate kernels | Joined kernels | Median sum before | Median sum after |
| --- | ---: | ---: | ---: | ---: |
| Low-order wavefront sensor (LLOWFS), 1024² | 3 | 1 | 71.33 µs | 40.80 µs |
| Self-coherent camera (SCC), three 512² packs | 6 | 3 | 32.83 µs | 24.00 µs |

[Kernel durations](boundaries.csv) are from Nsight Systems, 30 optical
samples per version across two ten-endpoint and two five-midpoint
exposures. For LLOWFS the measured group begins at the propagation join
that precedes interpolation and phase application. For SCC it begins
after the final power reduction for each anchor. The sum of median
savings over five samples is about 197 µs. This estimates device work
and excludes unrelated kernels and host scheduling.

A 1024² ComplexF32 field read and write plus a Float32 OPD read account
for 20 MiB. Three 512² ComplexF32 field reads and writes account for
12 MiB more. These are omitted array accesses, or 160 MiB per
five-midpoint exposure. The OPD output and power reduction remain.

[Graph trace](exposures.csv) and [stage totals](stages.csv) show 2,587
kernels per midpoint exposure, down from [2,612](../2026-12-14-propagation-joins/exposures.csv).
The eight graph launches, eight event waits and data transfers (1,815,440
bytes to the GPU, 146 bytes back) were unchanged. Ten-endpoint exposures
went from 5,212 to 5,162 kernels with 13 launches. All 15,498 kernels
in the four measured exposures ran inside captured graphs.

## Measured memory traffic

| Selected passes per sample | L2 separate | L2 joined | DRAM separate | DRAM joined |
| --- | ---: | ---: | ---: | ---: |
| LLOWFS screen | 50.05 MiB | 30.01 MiB | 41.48 MiB | 22.22 MiB |
| Three SCC packs | 34.50 MiB | 22.25 MiB | 17.45 MiB | 13.64 MiB |
| Total | 84.55 MiB | 52.26 MiB | 58.93 MiB | 35.86 MiB |

[Hardware counters](counters.csv) show 38.2% less L2 traffic and
39.2% less DRAM traffic in these passes. The L2 change is close to
the logical 32 MiB reduction. Cache reuse and writeback affect how much
of that reaches DRAM. The LLOWFS join reached 77.9% of sustained peak
DRAM throughput and 64.4% SM throughput. The joined SCC packs reached
62.5–63.0% DRAM and 40.0–41.2% SM throughput. Neither measurement
classifies the whole simulation.

The [driver](counters.jl) replays separate then joined camera graphs on
the second probe. The filtered report contains 245 kernels. LLOWFS IDs
4–6 correspond to ID 24. For the fringed SCC, each normalization and
its following pack (41–42, 75–76, 109–110) correspond to packs 146, 179
and 212. Values sum `lts__t_bytes.sum` or both DRAM byte counters across
the selected nodes. Nsight Compute used seven replay passes without
locking clocks or flushing caches. These are single profile observations.
Timing uses independent runs with no profiler collecting counters.

## Warmed timing

| Captured work | Separate median | Joined median | Separate p95 | Joined p95 |
| --- | ---: | ---: | ---: | ---: |
| LLOWFS | 1.764 ms | 1.738 ms | 1.799 ms | 1.771 ms |
| Fringed SCC | 2.602 ms | 2.587 ms | 2.827 ms | 2.813 ms |
| Unfringed SCC | 2.472 ms | 2.466 ms | 4.355 ms | 3.751 ms |
| Full five-midpoint exposure | 30.677 ms | 30.599 ms | 32.061 ms | 32.126 ms |

The [camera measurements](cameras.csv) alternate two captures over eight
blocks of 16 synchronized replays each. The [full comparison](timing.csv)
rotates four variants over eight blocks of eight exposures each, using the
same device buffers, commands, FFT plans and detector states.
Restoring only the separate screen gave 30.654 ms and restoring only the
separate normalization gave 30.529 ms. The joined version was faster
than the original in six of eight paired blocks. The 0.26% difference
in overall medians is small relative to the spread. These timings do
not resolve the individual contributions to full exposure latency.
The per-camera timings and kernel traces more clearly show the savings.

The `clocked` rows compare separate and combined graph **submissions**
with both optimizations active. That earlier timing window showed higher
variance. Use the `comparison` rows to compare FFT passes. Each timing
row retains the per-block medians. No outliers were removed.

## Correctness and allocations

Against CPU, the largest [relative errors over three camera probes](errors.csv)
were 5.70 × 10⁻⁶ for complex fields, 5.28 × 10⁻⁶ for intensity and
2.69 × 10⁻⁶ for total flux. These are relative L₂ norms for fields and
images and absolute relative differences for flux. Reported errors matched
between joined and separate variants on each probe. Each captured call
overwrote poisoned field and image destinations. The [fringe difference](fringe.csv)
in the fitted region had a maximum relative L₂ error of 5.53 × 10⁻⁶.

The [clocked comparison](parity.csv) also verified CPU images and flux at
the same sampling instants for both exposure rules. Worst five-midpoint
errors were 5.20 × 10⁻⁶ and 2.69 × 10⁻⁶ respectively. The checks cover
command changes within and between exposures, detector publication,
chopping, reset and repeatability. Each timed block passed zero host
bytes under Julia `@allocated` and zero CUDA.jl allocator bytes.
This measures warmed replay and excludes preparation and graph capture.

Focused tests passed 299 CPU train checks, 4,580 CPU compiled-path checks
and 7,985 CUDA checks. The CPU schedule subset passed all 59 checks after
adding two more assertions on independent normalization and a dark field
following a bright one. Tests exercise the nonuniform mask order, retention
of normalized checkpoints and centered OPD values, including nonzero
out-of-grid samples, on Float32 and Float64 trains. The SPIDERS replay
uses Float32. Test counts for the fitted case were 946 clocked checks,
127 camera checks and 604 exposure comparison checks.

## Scope and reproduction

AOS `main` at `7b192bef29d490af5dd5b740d685e70f78bb0351` in
`/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl` already included
the uncommitted [coefficient and mask changes](../2026-12-14-propagation-joins/README.md)
and their benchmark evidence. The starting tracked diff had SHA-256
`c87ea1aaac74691334fc53b9ecd912e7cac22304ba5fc20bb5375181de964e8d`.
Commit `2a7bd764` contains the preceding propagation changes and
the comparison hooks in the benchmark harness.
The [comparison](../../../cuda/instruments/fft_boundaries.jl) reinstates
each intermediate write independently on the same prepared data.
The reference trace came from the preceding coefficient and mask run.

The simulation checkout was `3e36e2ff76e769e8b222b9cccb876d666fcd3437`
with unrelated edits. The fitted model without ghosts used `sky.yaml`
SHA-256 `368a09a2755b61a10175a9422bad935c8e374239b7aacf1fec9dc1bc75129eef`.
See the [instrument environment and model provenance](../2026-12-14-prepared-optics/README.md#reproduction).
The clocked replay includes both detectors and both chopper states.
It excludes transport and the RTC.

Julia 1.13.5, CUDA.jl 6.6.0, GPUCompiler 2.29.0, Proper 0.4.6,
AdaptiveOpticsSimPipeWireHIL 0.6.1, PipeWireAORTC 0.9.0, RTX 3080
(sm_86, 5 MiB L2), driver 620.70.06, Nsight Systems 2026.3.2,
Nsight Compute 2026.3.1. The project requires Julia 1.13 and excludes
LTS 1.10. Use an isolated copy of the CUDA instrument environment
pointing to the checkout.

```sh
sim=../adaptive-optics-simulations
scripts=benchmarks/cuda/instruments
results=benchmarks/results/platform/2026-12-14-fft-boundaries
export OPENBLAS_NUM_THREADS=1
jl=(julia --startup-file=no -t1 --project="$envdir")
"${jl[@]}" -e '
    using AdaptiveOpticsSim, Test, Proper, LinearAlgebra, YAML, FITSIO, FFTW
    import AdaptiveOpticsSim.Backends
    Backends.set_fft_provider_threads!(1)
    include("test/proper/prepared_train.jl")
    check_prepared_train(Array, Backends.HostComputeDevice())
    include("test/proper/compiled_paths.jl")'
"${jl[@]}" test/cuda_compiled_paths.jl
"${jl[@]}" test/cuda_proper_optical_train.jl
"${jl[@]}" "$scripts/clocked_exposures.jl" cuda "$sim"
"${jl[@]}" "$scripts/fft_boundaries.jl" cuda "$sim"
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=stop \
    --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
    --output=optical "${jl[@]}" "$scripts/clocked_exposures.jl" cuda "$sim" trace
python3 -B benchmarks/check_cuda_capture.py --exposures optical.sqlite

metrics=gpu__time_duration.sum,dram__bytes_read.sum,dram__bytes_write.sum,lts__t_bytes.sum
for name in dram__throughput lts__throughput sm__throughput sm__pipe_fma_cycles_active smsp__issue_active sm__warps_active
do
    metrics="$metrics,$name.avg.pct_of_peak_sustained_elapsed"
done
ncu --clock-control none --cache-control none --profile-from-start off \
    --graph-profiling node --kernel-name-base function \
    --kernel-name 'regex:.*(propagation_join_kernel|ka_apply_centered_map_kernel|interpolate_grid_kernel|compiled_paths_normalize_kernel|propagation_pack_kernel).*' \
    --metrics "$metrics" --export passes "${jl[@]}" "$results/counters.jl" cuda "$sim"
ncu --import passes.ncu-repz --csv --page raw --print-units base --print-kernel-base function
```
