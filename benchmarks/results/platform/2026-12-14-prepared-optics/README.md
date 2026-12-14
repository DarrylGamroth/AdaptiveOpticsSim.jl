# Prepared optical propagation on the fitted SPIDERS replay

## Production changes

The five-midpoint exposure dropped from 2,812 to **2,612 kernels** on
the RTX 3080. Each exposure still needs eight graph submissions and eight
explicit event waits. The clocked run includes the host source, optical
inputs, both cameras, integration, readout and callback boundaries.
It excludes RTC work, transport, pacing and downloading frames.

| Work in one SCC sample | Kernels saved | Condition |
| --- | ---: | --- |
| Entrance mapping | 16 | Three wavelengths share the identical interpolation operator and live inputs. Refresh both real maps once per sample. |
| Image filtering | 12 | All transfers and phase multipliers equal one, with ordered sources and no defocus or ghost paths. Apply the calibrated main phase. |
| Propagation | 12 | Keep the same FFT storage across adjacent transforms. Apply masks between transforms and respect every checkpoint. |

The mirror maps still differ across wavelengths. All three run on every
sample. The [node trace](exposures.csv) passed the CUDA capture checker
with 15,648 captured kernels across four exposures, one fringed and one
unfringed per sampling rule. Each midpoint exposure still moves 1,815,440
bytes to the device and 146 bytes back. The savings are internal to the
cameras. There is no new host transfer.

| Combined clocked replay | Prior median | Current median | Prior p95 | Current p95 |
| --- | ---: | ---: | ---: | ---: |
| Five midpoints | 30.33 ms | 29.42 ms | 32.20 ms | 30.82 ms |
| Ten endpoints | 60.53 ms | 58.82 ms | 62.75 ms | 62.25 ms |

The [previous timing](../2026-12-14-spiders-optics/repeat.csv) was a
separate run. The 3.0% lower midpoint median is an observed difference,
with no claim of an isolated per-change speedup. [Unprofiled timings](timing.csv)
cover eight blocks of eight exposures per variant, rotating the order and
exercising both chopper phases before each timed block. All timed clocked
blocks reported zero host and CUDA allocator bytes.

Averaged over the two midpoint phases, [summed kernel durations](stages.csv)
were 23.39 ms, down from 24.40 ms. FFT kernels accounted for 11.03 ms
and the propagation joins and coherent merge for 7.46 ms. Together those
two groups account for 79.0% of kernel time. Overlapping kernels count
separately in this sum. Mean kernel union time was 23.31 ms. Even the
optical kernels alone remain well above the simulated 10 ms period.

For the trace breakdown, order by device start within each graph launch.
The first 67 kernels are the low-order camera (LLOWFS), then 448 SCC
kernels, then acquisition. The last three submissions contain acquisition
only. In zero-based order the SCC input checks and preparation occupy
67–73 and the entrance mapping 74–81. Anchor starts are 82, 224 and 365.
Each mirror map and phase occupies offsets 28–33 and resampling starts
at offset 138. Main phase occupies 506–508 and spectral synthesis and
output 509–514. The optical kernel names matched in all 15 samples
of each phase.

## Should phase tables or FFT ordering change?

We compared the production schedule and three alternatives within
one process. All used the same five midpoints, live inputs, calibration,
wavelengths, detector integration and callbacks. Graphs share the same
device arrays and run serially. All 602 exposure checks passed. Each
variant reproduced the command sequence and pupils, matched the production
frames and total flux within tolerance, reset exactly and allocated zero
warmed host and device bytes.

| Optical representation | Median | p95 | Blocks faster than production |
| --- | ---: | ---: | ---: |
| Current phase planes, serial anchors | 29.420 ms | 31.096 ms | — |
| Reconstruct phase on use | 29.264 ms | 30.993 ms | 5/8 |
| Batch three wavelength FFTs | 31.834 ms | 33.361 ms | 0/8 |
| Both changes | 30.954 ms | 32.570 ms | 0/8 |

Keep the current optical defaults. The axis representation is a strong
storage option. Its 0.53% lower exposure median is small relative to the
variation across blocks. Batching removed 88 of 448 kernels per SCC sample
but took 8.2% longer per exposure and required additional workspace.

The [camera measurements](cameras.csv) include one captured launch per
sample through the camera output, followed by blocking synchronization.
Each variant used 128 samples in eight alternating blocks of 16. The
[full-exposure comparison](../../../cuda/instruments/optical_exposures.jl)
then recaptured the candidate computations inside native AOS graphs.

| Camera | Production median | Trial median | Kernel nodes per sample |
| --- | ---: | ---: | ---: |
| LLOWFS, phase axes | 1.876 ms | 1.779 ms | 67 → 67 |
| SCC fringed, FFT batch | 2.564 ms | 2.986 ms | 448 → 360 |
| SCC unfringed, FFT batch | 2.420 ms | 2.844 ms | 448 → 360 |

The axis trial was faster in all eight camera blocks. Batching was
slower in all eight for both SCC cameras. This isolates the cost of
changing FFT layout and the accompanying packing, joins and scratch
without attributing it to a specific hardware limit.

## Correctness and allocations

The compiled path selectors passed 4,576 CPU and 6,935 CUDA checks.
Coverage includes Float32 and Float64, odd and even grids, checkpoints,
changed entrance OPD and attenuation, a distinct interpolation operator,
nearly neutral filters and invalid input rejection. Final CPU checks
include two additional assertions for cancellation before any shared
map is touched. The CUDA selector preceded this CPU callback adjustment.
The subsequent trace, camera and exposure trials used the adjusted code.

The clocked comparison passed all 946 checks with the original tolerances.
It changed the mirror command at 4 ms and 10 ms, checked each branch
and both chopper phases, discarded a partial exposure, then verified
exact replay after reset. The [maximum errors against CPU](parity.csv)
for the five-midpoint exposures were 5.200 × 10⁻⁶ in relative image
norm and 2.683 × 10⁻⁶ in relative flux. Five midpoints and ten endpoints
evaluate different time quadratures. Both comparisons used the matching
CPU rule.

The [camera trials](../../../cuda/instruments/optical_execution.jl) used
three matched pupil and mirror probes. Before each replay the output
fields and image were poisoned with NaNs. Across production and trial
variants the [maximum relative errors](errors.csv) against CPU were
5.704 × 10⁻⁶ for complex fields, 5.282 × 10⁻⁶ for intensity images and
2.712 × 10⁻⁶ for total flux. The [signed fringed minus unfringed image](fringe.csv)
over the 12,703 calibrated pixels had a maximum relative L₂ error of
5.532 × 10⁻⁶. This is a backend and scheduling comparison, using the
same optical prescription on CPU and CUDA.

One unfringed SCC timing block in the first standalone camera pass
recorded 64 process-wide host bytes and zero device bytes. There was
no stack for that event. The camera repeat passed 125 checks, including
zero host and device bytes in all 48 timed blocks. A separate
[allocation profile](allocation_profile.csv) reported zero bytes and no
sampled allocations in 2,304 additional camera replays. The original
64-byte reading remains unattributed. To repeat the diagnostic, use
each warmed camera graph in its prepared context after timing. Warm
`record_optics!` and the profiler wrapper on a 32-entry integer vector.
Alternate variants for 12 blocks each, clearing `Profile.Allocs` before
each block. Profile only `record_optics!` at sample rate 1, stop in
`finally` and fetch the allocation stacks after each block.

## What the measurements can establish

The 1024² low-order camera uses 19 folded 513² complex phase tables.
The alternative reads two 513-element vectors per phase and computes
`x[j] * y[i]` at the point of use. Preparation checked every reconstructed
coefficient for equality. Both variants reuse the same optical multipliers,
geometry, FFT plans and pixel integration. Phase storage falls from
40,001,688 to 155,952 bytes (99.61%). These are persistent table sizes.
Cache behavior determines the actual DRAM traffic. The additional product
can also change the compiler's choice of fused arithmetic in the surrounding
expression. The output checks therefore compare fields and images separately.

The 512² self-coherent camera (SCC) experiment changes the FFT batch
dimension only in the last independent group of the entrance path. It
retains each wavelength's mask, edge, phase, gain and subsequent coherent
combination. The additional three-plane array costs 6,291,456 bytes per
prepared camera, excluding FFT work areas. Both experiments are confined
to the benchmark. Neither reduces the optical grid or spectral samples.

Nsight Systems measures the stream timeline. To distinguish a memory
ceiling from an arithmetic ceiling, sample the dominant FFT, join and
interpolation kernels individually in [Nsight Compute](https://docs.nvidia.com/nsight-compute/ProfilingGuide/index.html).
Check SM, DRAM and L2 throughput and arithmetic intensity against their
respective ceilings. Low utilization of all three warrants checking
occupancy, dependencies and launch gaps. On this host Nsight Compute
2026.3.1 recognized the GA102 metrics but returned
[ERR_NVGPUCTRPERM](https://developer.nvidia.com/ERR_NVGPUCTRPERM)
on a warmed 512² complex Float32 FFT. The driver restricts performance
counters to administrators. Driver policy, GC and clock settings were
left unchanged. The timing and storage comparisons alone cannot establish
which physical resource saturates.

## Reproduction

Local main started clean at `a7f93e5533abdb318209d2e5f8a961981623be35`
in `/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl`. Measurements
include the working changes here. The sibling simulations repository
was at `3e36e2ff76e769e8b222b9cccb876d666fcd3437` with unrelated local
edits. The fitted model without ghosts retained the [previous](../2026-12-14-spiders-optics/README.md#reproduction-and-attribution)
`sky.yaml` SHA-256 of `368a09a2755b61a10175a9422bad935c8e374239b7aacf1fec9dc1bc75129eef`.
Use the [same Julia environment and Nsight Systems command](../2026-12-14-clocked-replay/README.md#reproduction).
Julia 1.13.5, CUDA.jl 6.6.0, Proper 0.4.6, PipeWireAORTC 0.9.0,
AdaptiveOpticsSimPipeWireHIL 0.6.1, GeForce RTX 3080, driver 620.70.06,
Nsight Systems 2026.3.2. The project excludes Julia LTS 1.10.14.
One Julia, BLAS and FFT thread. Other host jobs and normal clock
variation can affect small timing differences.

```sh
sim=../adaptive-optics-simulations
export OPENBLAS_NUM_THREADS=1
jl=(julia --startup-file=no -t1 --project="$envdir")
"${jl[@]}" -e '
    using AdaptiveOpticsSim, LinearAlgebra, Test, Proper, YAML, FITSIO, FFTW
    import AdaptiveOpticsSim.Backends
    Backends.set_fft_provider_threads!(1)
    @testset "Compiled paths" begin
        include("test/proper/compiled_paths.jl")
    end'
"${jl[@]}" test/cuda_compiled_paths.jl
scripts=benchmarks/cuda/instruments
"${jl[@]}" "$scripts/clocked_exposures.jl" cuda "$sim"
"${jl[@]}" "$scripts/optical_execution.jl" "$sim"
"${jl[@]}" "$scripts/optical_exposures.jl" cuda "$sim"
```
