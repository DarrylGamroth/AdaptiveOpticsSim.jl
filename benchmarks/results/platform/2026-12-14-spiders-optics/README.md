# SPIDERS optical computation after CUDA graph composition

On the RTX 3080, FFTs and the kernels that apply phase, gain and masks
between propagations took **18.03 ms per five-midpoint exposure**, 73.9%
of summed kernel time. The optical work alone exceeds the simulated 10 ms
exposure. The next low-risk experiment is to interpolate each distinct
entrance map once per source sample. A larger gain would require speeding
up the propagation itself.

## Profile

Two consecutive exposures per rule cover one fringed and one unfringed
self-coherent camera (SCC) frame. Both include the low-order wavefront
sensor (LLOWFS). The [node trace](exposures.csv) passed the
[capture check](../../../check_cuda_capture.py) and all ten preparation checks.
All 16,848 kernels belonged to a graph in the submitting NVTX range.

| Per exposure | Graph launches | Kernels | LLOWFS ms | SCC ms | Acquisition ms | Kernel union ms | Profiled wall ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Five midpoints, fringed | 8 | 2,812 | 9.53 | 15.34 | 0.16 | 24.93 | 38.36 |
| Five midpoints, unfringed | 8 | 2,812 | 9.47 | 14.16 | 0.15 | 23.70 | 39.43 |
| Ten endpoints, fringed | 13 | 5,612 | 19.06 | 30.60 | 0.28 | 49.74 | 75.57 |
| Ten endpoints, unfringed | 13 | 5,612 | 19.07 | 29.27 | 0.28 | 48.43 | 77.87 |

Camera columns sum individual kernel durations, including optical input
checks and pixel integration. Acquisition includes the conditional decisions,
exposure integration, readout and clears. The union counts overlapping
intervals once. Each midpoint exposure had eight explicit event waits.
The [unprofiled comparison](../2026-12-14-clocked-replay/README.md#warmed-wall-time)
is the appropriate baseline for speed. This trace includes profiler overhead
and other Julia jobs were running on the host.

Mean [stage times](stages.csv) over the two midpoint phases follow.
The [kernel breakdown](kernels.csv) groups by CUDA short name across
both cameras. One FFT can use several kernels.

| Work | LLOWFS ms | SCC ms | Total ms |
| --- | ---: | ---: | ---: |
| Propagation FFTs | 5.033 | 5.950 | 10.982 |
| Propagation joins, including the coherent merge | 3.594 | 3.448 | 7.043 |
| Remaining camera kernels | 0.872 | 5.348 | 6.220 |
| All camera kernels | 9.499 | 14.746 | 24.245 |

The SCC FFT column covers 512² propagation. The 221² shift filter is
counted separately within the remaining camera work. Across cameras
the total including acquisition is 24.400 ms. Nsight Systems measures
durations. No hardware throughput counters were collected, so bandwidth
and arithmetic saturation remain unresolved.

## Next generic experiments

Times below are the current cost of the affected kernels. Replacement
work and scheduling determine the eventual savings.

1. **Reuse identical entrance interpolation within one sample** (0.545 ms,
   80 repeated kernels). All three anchors bind the same 512 × 72 matrix
   K. For each of OPD and log attenuation, [interpolation](../../../../ext/compiled_paths.jl)
   computes real(K X Kᵀ) three times. The transpose is unconjugated.
   Prepare one pair of resident real destinations for the identical input
   and operator bindings. Recompute them on every sample. Keep the phase
   at each wavelength and the subsequent exp(−attenuation) in their
   [existing order](../../../../ext/compiled_paths/execution.jl). The 512 × 128
   mirror matrices differ by up to 1.18 × 10⁻⁶ in relative norm from the
   first anchor. Those mappings must stay separate.
2. **Bypass a provably identity image filter** (0.242 ms, 60 kernels).
   The only fast path has no defocus. Every shift transfer and all three
   output phase planes are exactly unity in the loaded FITS data.
   The opposing circular shifts cancel even on the odd 221² grid.
   Bind the corrected source directly to synthesis when ownership permits.
   Preserve the [nontrivial main phase](../../../../ext/compiled_paths/field_merge.jl)
   and handle nonidentity, ghost and mixed batches on the existing path.
   Skipping the FFT round trip changes rounding, so compare complex fields
   as well as detector products.
3. **Keep fields in FFT order across adjacent propagation groups**
   (0.690 ms, 105 kernels). The [schedule](../../../../ext/compiled_paths/scheduling.jl)
   leaves three internal unpack/pack boundaries per anchor. One includes
   a separate mask multiply. Test a bounded join across each compatible
   boundary, retaining the mask, scale, phase order and field-precision
   conversions. Exclude live screens, normalization and checkpoints.
   The replacement still has to apply the optical factors.
4. **Benchmark propagation at fixed sampling**. These three small regions
   together account for only 6.1% of kernel time. Test the existing
   [axis phase representation](../../../../ext/proper_prepared_train.jl) against
   cached planes for the 1024² train only where it reconstructs each
   coefficient exactly. For the 512² train compare serial and batched
   same-direction transforms across independent wavelength planes, retaining
   each plane's own multipliers. Include packing, scratch and complete
   exposure time. Neither gain is established by this trace.

For every candidate keep all five midpoints, three anchors, eight channels
and both chopper phases. Compare complex planes, images, flux and signed
fringe differences under matched pupils, including changed attenuation
and mirror commands. Check invalid inputs, command adoption at 4 and 10 ms,
partial reset, graph coverage, zero warmed host and device allocations and
unprofiled paired times before enabling a change.

## Transfer accounting

Per midpoint exposure, 45 host-to-device copies moved 1,815,440 bytes
in 0.563 ms on average. Per sample there were three 128² Float32 mirror
uploads, four 102² Float32 pupil planes and two eight-byte overlaps.
Sixteen device-to-host copies moved 146 bytes in 0.026 ms. The 4-byte
status copy calls spent 15.54 ms in the host API, of which 15.36 ms
overlapped the graph kernel spans. The actual five device transfers took
4.90 µs combined. Removing that check cannot be credited with the
overlapping optical time.

The union of kernel, copy and memset intervals averaged 24.94 ms, leaving
13.95 ms of the profiled host range outside these activities. That includes
the host source and profiler effects. A separate source timing would be
needed to assign the gaps. These traces exclude the RTC, transport,
pacing and frame download.

## Numerical and allocation checks

The unprofiled run at the committed revision passed all 946 assertions.
The CPU and CUDA comparison used commands changing within the first
exposure at 4 ms and on the boundary at 10 ms. Detector frames, pupil
samples and mirror maps agreed exactly between separate and combined
CUDA execution and after discarding a partial exposure and resetting.
The table reports the maximum over both cameras and both phases.

| Rule | CUDA vs CPU relative image norm error | Relative total flux error |
| --- | ---: | ---: |
| Five midpoints | 5.321 × 10⁻⁶ | 2.837 × 10⁻⁶ |
| Ten endpoints | 5.297 × 10⁻⁶ | 2.831 × 10⁻⁶ |

The subsequent process-wide allocation assertion stopped the first
timing pass in block 5, case 3 (combined endpoints). It counted 288
host bytes and zero device bytes across eight exposures, the same size
seen in the [earlier run](../2026-12-14-clocked-replay/README.md#warmed-wall-time).

An isolated GPU repeat kept the same `benchmark!` and its strict assertions.
The first complete [repeat](repeat.csv) passed all 32 timed blocks, including
64 exposures per mode and rule. Separate and combined midpoint medians
were 30.65 and 30.33 ms, with p95s of 31.93 and 32.20 ms. The large
change in submission count again gave only a small change in wall time.
A second timing pass after allocation profiling stopped at the same
288 host bytes and zero device bytes in block 7, case 4 (combined
midpoints). The unprofiled events have no stacks to establish their
individual origins.

The separate [allocation diagnostic](allocations.csv) covered 24 blocks
of 32 combined exposures per rule, 1,536 in total. All blocks measured
zero device bytes. There were no host allocation stacks inside the replay
loop. Endpoint block 13 and midpoint block 22 each recorded 288 process-wide
host bytes. In both, Julia reported a single 272-byte allocation on the
same background task, distinct from the replay task. Both had this stack
from allocating function to task entry.

```text
rehash!                      iddict.jl:62
setindex!                    iddict.jl:82
preserve_handle              libuv.jl:65
_trywait                     asyncevent.jl:180
wait                         asyncevent.jl:203
drain_retired_periodically   CUDACore/src/resources/lifecycle.jl:353
```

The timer rehashed Julia's handle table. Keep periodic cleanup and GC
enabled. A process-wide zero cannot be guaranteed for an arbitrary
measurement window. The allocation assertion remains strict.

To repeat the diagnostic, use the CUDA plants in
[clocked_exposures.jl](../../../cuda/instruments/clocked_exposures.jl),
the second probe command and the counting callback. Warm both `record!`
and its profiled wrapper on a 32-element `Vector{Int}` per rule. Alternate
the combined endpoint and midpoint runs. Exercise both phases before
each block, then clear `Profile.Allocs`, start at sample rate 1, call
`record!` and stop profiling in a `finally` block. Check frame counts
and fetch stacks after profiling. Compare each allocation's task with
`pointer_from_objref(current_task())` on the caller. Profiling the outer
call also observed the diagnostic wrapper boxing its prepared argument
(11,976 bytes) and returned counters (32 bytes). Both stacks start in
the wrapper outside the measured loop. The CSV preserves the raw loop
counters and counts the wrapper events separately.

## Reproduction and attribution

Local main at `f1701a53335ec0744b3203b5a05aa7091f410b29` in
`/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl`, clean after
committing the replay and its measurements. The sibling simulations
checkout was at `3e36e2f` with unrelated ongoing edits. Its fitted broadband
main-beam model without ghosts had SHA-256
`368a09a2755b61a10175a9422bad935c8e374239b7aacf1fec9dc1bc75129eef`
for `sky.yaml`. All 87 referenced array hashes matched. The model,
source and detector sampling match the [replay setup](../2026-12-14-clocked-replay/README.md#reproduction).
Use that environment and the same unprofiled and Nsight commands with
Julia 1.13.5, one thread, CUDA.jl 6.6.0, Proper 0.4.6, driver 620.70.06
and Nsight Systems 2026.3.2. AOS requires Julia 1.13, excluding LTS 1.10.
The extra short-name report uses the same export.

```sh
python3 -B benchmarks/check_cuda_capture.py --timings --exposures "$out/clocked.sqlite" > kernels.csv
```

For this trace only, order kernels by device start within each launch
identified by API correlation. The first 67 are LLOWFS, then 488 SCC
kernels through the output copy. The remainder and the three callback
submissions are acquisition. The same optical name sequence recurred in
all 15 samples of each phase. Zero-based SCC anchor starts within each
optical submission are 74, 228 and 381. Relative to each start, entrance
mapping occupies 2–5 and 7–10, mirror mapping and phase 37–42, the three
internal boundaries 22–23, 70–72 and 78–79, and resampling 150 through
the end of the anchor. The last anchor ends at 533. Main phase, shift and
synthesis/output occupy 534–536, 537–548 and 549–554 respectively. Group
the remaining propagation kernels by FFT, join/merge and pack/transfer
names. For each exposure merge overlapping GPU time intervals before
subtracting from the NVTX range. The 4-byte API overlap is the portion
of each status call within its launch's first-to-last kernel span.
