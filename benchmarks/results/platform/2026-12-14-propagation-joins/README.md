# Propagation joins on the fitted SPIDERS replay

The two cameras reuse the existing PROPER joins. The changes affect
coefficient storage and indexing. Propagation order, optical gains,
pupil and detector sampling, command timing and graph boundaries stay fixed.

## What the joins read

The 1024² low-order camera (LLOWFS) keeps 19 pairs of complex Float32
axes in place of 19 folded 513² phase tables. This reduces persistent
phase storage from 40,001,688 to 155,952 bytes (99.61%). Preparation
checks the entire table against the reconstructed product. Any FFT
normalization remains on the same factor. Each lookup now reads two
short, reusable vectors and computes a complex product. This trades
arithmetic for a smaller working set. A failed check retains the plane
path on this grid.

Both cameras can use a quadrant for a mask that reflects exactly about
both FFT origins. The join computes `min(i, n + 2 - i)` for each
one-based coordinate. Asymmetry retains full spatial storage. Scalar
trains use real samples only when every imaginary component equals +0
including its sign.

The [machine-code check](loads.jl) runs a 512² complex Float32 PROPER
join with a shifted, nonuniform real edge and 16 × 16 thread blocks.
Both versions matched the independently shifted CPU reference exactly.
On the RTX 3080, the original index vectors required one 64-bit field
load and three 32-bit global loads per output. With computed indices
only the field and the 32-bit edge load remain. This removes 2 MiB
of logical index reads from this full-plane lookup, even though the
two axes shared just one 2 KiB table. The sample has no other mask
or active phase. Other join specializations carry their own operands.

Seven of the 14 LLOWFS masks admitted real storage and 11 admitted
reflection. The previous layout stored 11 complex 513² quadrants, three
complex 1024² planes and one 1024-element Int32 index table. The mask
cache fell from 48,328,792 to 34,672,708 bytes. With the phase tables
included, the prepared cache fell from 88,330,480 to 34,828,660 bytes
(60.57%). These figures exclude field buffers, FFT plans and the original
prescription.

## End-to-end result

| Fitted exposure | Before median | After median | Before p95 | After p95 |
| --- | ---: | ---: | ---: | ---: |
| Five midpoints | 29.429 ms | 28.848 ms | 30.661 ms | 30.106 ms |
| Ten endpoints | 59.666 ms | 57.682 ms | 61.645 ms | 60.067 ms |

The [unprofiled runs](timing.csv) include the host source, both camera
paths, command changes, detector integration and callbacks. They exclude
RTC work, transport, pacing and frame downloads. Each row covers 64
exposures per revision in eight blocks of eight. The clocked benchmark
rotates the sampling and submission rules. We compared separate processes
for each revision. The 1.98% lower midpoint median still exceeds the
simulated 10 ms period.

An earlier baseline overlapped test work and measured 30.580 ms for
five midpoints. The table uses the repeat without concurrent test
execution. It agrees with the [previous 29.42 ms baseline](../2026-12-14-prepared-optics/README.md).
For a tighter comparison, [alternating camera blocks](cameras.csv) hold
the compact masks fixed. LLOWFS took 1.753 ms with phase axes versus
1.850 ms with planes, faster in all eight blocks of 16 replays. The
fringed and unfringed SCC cameras took 2.579 and 2.447 ms respectively.
Their earlier values were 2.564 and 2.420 ms. The measurements do not
show a consistent SCC speedup.

The [CUDA graph checker](../../../check_cuda_capture.py) verified 15,648
captured kernels in four [traced exposures](exposures.csv). Both chopper
phases used eight launches, eight event waits and 2,612 kernels per midpoint
exposure. Transfers were unchanged at 1,815,440 bytes to the GPU and
146 bytes back. Ten endpoints used 13 launches and 5,212 kernels.
Averaging the two midpoint phases, [summed join durations](stages.csv)
fell from 3.616 to 3.110 ms for LLOWFS. SCC joins including the coherent
merge took 3.840 ms versus 3.844 ms previously. The stage breakdown uses
the same kernel ordering as the [earlier trace](../2026-12-14-prepared-optics/README.md).
These are device times. The end-to-end table uses separate unprofiled runs.

## What the counters show

[Nsight Compute](counters.csv) sampled all 737 FFT and join invocations in
one evaluation of each of the three cameras per revision. Both runs reproduced their
native CUDA images exactly. Totals below use decimal MB. The percentages
are median throughput relative to each subsystem's sustained peak.

| Joins per camera | DRAM reads before → after | DRAM writes before → after | L2 traffic before → after | After DRAM | After SM |
| --- | ---: | ---: | ---: | ---: | ---: |
| LLOWFS, 19 | 284.9 → 204.3 | 178.5 → 175.8 | 700.2 → 511.3 | 83.8% | 27.8% |
| SCC fringed, 99 | 353.8 → 336.0 | 358.7 → 336.4 | 1,009.1 → 1,002.9 | 74.3% | 24.8% |
| SCC unfringed, 99 | 337.4 → 295.4 | 357.1 → 302.7 | 972.3 → 965.3 | 71.4% | 29.4% |

LLOWFS reduced join DRAM reads by 28.3%, total DRAM traffic by 18.0%
and L2 traffic by 27.0%. The added complex products raised median SM
throughput from 20.4% to 27.8%. The measured time and counter changes
support exchanging a little arithmetic for fewer memory accesses here.
The SCC L2 reduction was only 0.6–0.7%. Even the unchanged SCC FFTs
showed variation in profiled DRAM bytes between runs. The SCC DRAM
differences alone cannot establish savings attributable to the mask.

The updated LLOWFS regular and vector FFT stages reached median DRAM
throughputs of 74.3% and 88.9%, versus SM throughputs of 12.0% and
20.8%. The 512² unfringed SCC stages reached 50.9% and 51.6% DRAM
throughput, with 13.7% and 20.8% SM throughput. The 1024² data support
a bandwidth limit. The 512² FFTs also show [scheduling sensitivity](../2026-12-14-optical-throughput/README.md).
These counters cannot isolate a single limit for them.

Nsight Compute used seven kernel replay passes with no cache flush or
clock locking. This preserves the host settings but can change cache
state and clock rates across passes. The small kernels are especially
sensitive to this. The reported bytes refer to the profiled invocations.
Use unprofiled times for throughput and the separate Nsight Systems
trace for stage durations.

## Numerical checks and allocations

The focused CPU tests passed 275 checks and the CUDA optical train suite
passed 1,026. Tests cover Float32 and Float64, odd and even reflection,
one-ULP asymmetry, nonzero imaginary parts, negative zero, ownership after
overwriting the source, captured replay, reset and cache rejection.

The 127 camera checks compared three live pupil and DM probes against CPU,
poisoning output fields and images before replay. Maximum relative errors
for the [production cameras](errors.csv) were 5.704 × 10⁻⁶ in complex
field L₂ norm, 5.282 × 10⁻⁶ in image L₂ norm and 2.688 × 10⁻⁶ in
total flux. The [signed fringe](fringe.csv) reached 5.532 × 10⁻⁶.
The clocked run passed all 946 checks with unchanged tolerances, including
command changes at 4 ms and 10 ms and exact reset after a partial
exposure. Maximum [midpoint errors against CPU](parity.csv) were
5.200 × 10⁻⁶ in image norm and 2.692 × 10⁻⁶ in flux.

The same-process exposure comparison passed 604 checks. With compact
masks on both paths the five-midpoint medians were 27.763 ms for
production and 28.164 ms for the phase-plane control. Axes were faster
in eight of eight alternating blocks. The two experimental batched FFT
variants took 29.908 and 30.347 ms. They remain benchmark-only. Compare
within each experiment because absolute timing varies between runs.

Every completed timing row passed the original zero-byte assertions
for Julia host and CUDA allocator bytes. The initial original-code replay
passed the 946 correctness checks, then stopped on a 16-byte host
reading. Two original-code timing attempts stopped on 288 and 304
host bytes. One attempt with the updated code stopped on 288 host bytes
in block eight of the phase-plane control. All four events reported
zero device bytes. Their sources remain unconfirmed. Each affected
comparison was repeated in full.

An additional [allocation diagnostic](allocation_profile.csv) ran 256
warmed exposures across the four variants. After warmup, rotate all
four variants for eight blocks each. For each block clear and start
`Profile.Allocs` at sample rate 1, call `Clocked.record!` on an eight-entry
timing view, stop the profiler in `finally` and fetch stacks afterward.
All 32 blocks measured zero host and device bytes inside the timed loop.
In each block the profiler also sampled 48, 11,976 and 32 bytes in
the outer profiling wrapper. No sampled stack contained `record!`
or `expose!`.

## Reproduction

AOS started clean on local `main` at `7b192bef29d490af5dd5b740d685e70f78bb0351`
in `/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl`.
The simulation checkout at `3e36e2ff76e769e8b222b9cccb876d666fcd3437`
had unrelated changes. The fitted model without ghosts retained
`sky.yaml` SHA-256 `368a09a2755b61a10175a9422bad935c8e374239b7aacf1fec9dc1bc75129eef`.
The [earlier run](../2026-12-14-prepared-optics/README.md#reproduction)
gives the instrument environment and model provenance.

Julia 1.13.5, CUDA.jl 6.6.0, GPUCompiler 2.29.0, Proper 0.4.6,
AdaptiveOpticsSimPipeWireHIL 0.6.1, PipeWireAORTC 0.9.0, RTX 3080
(sm_86, 5 MiB L2), default CUDA math, driver 620.70.06, Nsight Systems
2026.3.2. The project requires Julia 1.13 and excludes LTS 1.10.
Use an isolated copy of the CUDA instrument environment pointing to
the checkout. Use the original source revision for the baseline.

```sh
sim=../adaptive-optics-simulations
export OPENBLAS_NUM_THREADS=1
jl=(julia --startup-file=no -t1 --project="$envdir")
"${jl[@]}" -e '
    using AdaptiveOpticsSim, Test, Proper, LinearAlgebra
    import AdaptiveOpticsSim.Backends
    Backends.set_fft_provider_threads!(1)
    include("test/proper/prepared_train.jl")
    check_prepared_train(Array, Backends.HostComputeDevice())'
"${jl[@]}" test/cuda_proper_optical_train.jl
"${jl[@]}" benchmarks/results/platform/2026-12-14-propagation-joins/loads.jl
scripts=benchmarks/cuda/instruments
"${jl[@]}" "$scripts/clocked_exposures.jl" cuda "$sim"
"${jl[@]}" "$scripts/optical_execution.jl" "$sim"
"${jl[@]}" "$scripts/optical_exposures.jl" cuda "$sim"
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=stop \
    --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
    --output=optical "${jl[@]}" "$scripts/clocked_exposures.jl" cuda "$sim" trace
python3 -B benchmarks/check_cuda_capture.py --exposures optical.sqlite
```

For [hardware counters](counters.csv) use the [camera harness](../2026-12-14-optical-throughput/scaling.jl)
against both source trees. Nsight Compute 2026.3.1 had access to the
NVIDIA R620 `profiler-device` capability through the existing
performance-counter group. No reboot, clock change or driver reload
was needed. The two measurements ran in separate profiling windows.

```sh
metrics=gpu__time_duration.sum,dram__bytes_read.sum,dram__bytes_write.sum,lts__t_bytes.sum
for name in dram__throughput lts__throughput sm__throughput sm__pipe_fma_cycles_active smsp__issue_active sm__warps_active
do
    metrics="$metrics,$name.avg.pct_of_peak_sustained_elapsed"
done
ncu=/usr/local/cuda-13.4/bin/ncu
"$ncu" --clock-control none --cache-control none --profile-from-start off \
    --graph-profiling node --kernel-name-base function \
    --kernel-name 'regex:.*(regular_fft|vector_fft|propagation_.*join|merge_scc_fields).*' \
    --metrics "$metrics" --export "$out" "${jl[@]}" \
    benchmarks/results/platform/2026-12-14-optical-throughput/scaling.jl "$sim" counters
"$ncu" --import "$out.ncu-repz" --csv --page raw --print-units base \
    --print-kernel-base function > "$out.csv"
```

Set `out` to a fresh output prefix for each run. In launch order,
the first 59 rows represent LLOWFS, then 339 rows each for fringed
and unfringed SCC. Group by camera and kernel function. Sum bytes
and time. Take the median over kernel invocations for each percentage
of peak sustained throughput or activity. The `joins` subtotal includes
ordinary joins, fused joins, batch joins and coherent merge where present.
The fringed SCC also has 1024-block and 128-block FFT stages in
its batched path. Camera boundaries come from
graph order, independent of grid shape.
