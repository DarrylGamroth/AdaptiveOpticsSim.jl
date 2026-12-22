# GPI2 complete optical frames

[AOS #422](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/422)
and [Proper #6](https://github.com/DarrylGamroth/Proper.jl/issues/6) use
the generated GPI2 plant at adaptive-optics-simulations b8e8440.
The four graphs use a 240² pupil, a 960² Pyramid grid, 24 modulation
points and a 242 × 240 UInt16 camera with two zero rows. Where enabled,
the relay uses 480² propagation. Each cycle waits for the image and
stages changing woofer, tweeter and tip-tilt commands. The atmosphere,
optics, detector and camera transfer run in the same simulation. There
is no live transport, controller, pacing or physical instrument.

## Reproduction

On rtc (Ryzen 9 9950X3D, RTX 3080, driver 620.70.10) use Julia 1.13.5,
one Julia and BLAS worker, CUDA.jl 6.6.0, KernelAbstractions 0.10.9,
PipeWireAORTC 0.10.0, AdaptiveOpticsSimPipeWireHIL 0.6.2 and YAML.
Develop AOS 4e7696ea, Proper 69a3c15 and AOC 8ab9395 in a temporary
project. Keep a copy of [replay.jl](replay.jl) across revisions.
Use a private directory for the local Julia serialization files.
After recording, repeat with the revised sources and the same inputs.

```bash
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1
work=$(mktemp -d)
for backend in cpu cuda; do
    taskset -c 8-15 julia --startup-file=no --project="$baseline" \
        replay.jl "$backend" "$simulations" "$work" record
    taskset -c 8-15 julia --startup-file=no --project="$candidate" \
        replay.jl "$backend" "$simulations" "$work" compare
done
```

Check reset and compare the seventh camera, photon rate and available
relay product against the same backend. Run three warmed rounds of 12
CPU stream or 80 captured CUDA frames. Use the median of round medians.
Setup, compilation, allocation probes and node diagnostics are outside
frame timing. The host is shared. Exclude a heavily contended CPU rerun
and treat small differences across processes as inconclusive.

## Baseline

| Graph | CPU frame ms | CPU Pyramid ms | CPU relay ms | CUDA frame ms | CUDA Pyramid ms | CUDA relay ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| production | 84.01 | 82.83 | — | 3.338 | 3.256 | — |
| optical-reference | 123.36 | 83.57 | 37.99 | 3.831 | 3.355 | 0.563 |
| dm-plane-reference | 127.07 | 83.55 | 42.45 | 4.005 | 3.270 | 0.658 |
| pwfs-dm-planes | 112.40 | 83.72 | 27.00 | 3.812 | 3.352 | 0.523 |

CPU node timings use ten ordered passes. CUDA timings use events around
30 replays of separate node captures on the prepared stream. Those
launches add overhead and the medians need not sum to frame time.
In 12 additional optical-reference frames sampled with Julia Profile,
353 of 471 relay stack samples included FFT execution and 107 included
circular aperture application. The CPU uses the ordinary optical train,
so changing the prepared propagation kernel tiles did not address this
cost. Proper 1eadb21 reuses symmetric subpixel coverage on CPU.

## CUDA experiments

With [the batch override](../../../modulation_batch_override.jl) installed
before preparation, replay production for each divisor. The previously
selected batch of 24 was fastest. No modulation samples were dropped.

| Batch | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 24 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Frame ms | 4.299 | 4.122 | 3.852 | 3.741 | 3.598 | 3.505 | 3.434 | 3.353 |

Packing 240 active columns into the existing transposed FFT path took
3.497 ms versus 3.352 ms native in an ABBA replay. Relative photon-rate
error was 6.2 × 10⁻⁸. Changing the modulation fill, mask and integration
workgroups to 32 × 8, 64 × 4, 128 × 2, 32 × 4 or 64 × 2 gave
3.379–3.407 ms versus 3.386 ms on a shared host. Keep the current CUDA
batch, launch settings and native layout. No CUDA speedup is established.

## When the relay matters

The shared GPI2 configuration selects optical-reference. Its science
diagnostic and the separate-DM science diagnostic leave the sensor on
the composed-OPD branch. At the seventh frame of the baseline runs,
both produced exactly the production camera pixels on each backend.
Photon rates were identical on CUDA and differed by at most 5.74 × 10⁻⁸
in relative norm on CPU. This is one matched observation. Use production
when only the analytic sensor and noisy camera are needed. The
pwfs-dm-planes graph propagates a complex field to the Pyramid, changes
the measured image and needs its own reference and interaction calibration.

## CPU inverse accumulation

AOS applies the existing scaled inverse FFT to each modulation point.
For dense CPU matrices with a matching real scale, the revised loop
stores the normalized complex field and adds its intensity in the same
pass. Retaining the field lets a caller inspect the same pupil values.
The scale still applies before squaring. Other plans use their original
inverse operation. On a 960² Float32 array, three alternating trials of
30 pairs gave median inverse-and-accumulate times of 1.95–1.98 ms
before and 1.91–1.93 ms after. The isolated fields and accumulated
intensities agreed exactly.

[Individual frame trials](frames.csv) list the range and median in
milliseconds. Revised CUDA frames took 3.357, 3.848, 4.004 and 3.819 ms
in baseline table order. The recorded camera and optical products at
frame seven agreed exactly with the prior CUDA run in every graph.
Warmed CUDA probes recorded zero host and device allocation bytes.

## Paired CPU attribution

To control for plan choice, the [paired trials](paired.csv) used one
prepared graph per model. Local benchmark overrides selected the old
scalar ellipse loop from Proper 69a3c15 or the reflected version, and
the generic normalized inverse or fused CPU accumulation. Rotate the
three variants through all six orders. After each reset run three frames
then time four more. Check the seventh camera, photon rate and available
relay product for exact equality across variants. Time the relay and
Pyramid separately for three calls each. All comparisons passed.

| Frame median (ms) | Original | Reflected masks | Both changes |
| --- | ---: | ---: | ---: |
| production | 79.86 | 79.83 | 79.38 |
| optical-reference | 119.47 | 113.86 | 114.06 |
| dm-plane-reference | 107.86 | 102.41 | 102.11 |
| pwfs-dm-planes | 97.44 | 93.86 | 93.57 |

The production graph has no relay and serves as the control. The
reflection change saved about 5.5 ms in each science relay and 3.5 ms
in the sensing relay. The inverse fusion saved 0.25–0.88 ms in median
Pyramid node time versus the original. The whole-frame effect of fusion
was small and varied in sign. The optical-reference graph ran first.
An additional measured-planning experiment after that graph populated
FFTW wisdom for 480² transforms. The last two relay graphs could reuse
it in every variant. Compare columns within a row. Use fresh processes
for absolute timing and planning comparisons.

In the separate revised CPU replay, the frame medians were 80.17, 113.92,
118.35 and 103.74 ms in baseline table order. Host allocation probes were
zero. All seventh-frame camera pixels and relay products matched. The
largest relative photon-rate difference was 5.74 × 10⁻⁸. The paired
trials above isolate the changes from cross-process FFTW variability.

## Scoped FFTW planning

For [AOS #423](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/423)
use the change on AOS ffb6a3f7 with Proper ccd3e31 and FFTW.jl 1.10.0.
Append `"$work/relay.wisdom"` after `compare` above in a fresh process
with a new private path. This wraps system preparation in
`Backends.with_measured_ffts`. The measured rows in frames.csv include
all eligible host FFTs. CUDA is a control.

| Graph | CPU default ms | CPU measured ms | CUDA with scope ms |
| --- | ---: | ---: | ---: |
| production | 80.17 | 79.61 | 3.341 |
| optical-reference | 113.92 | 96.25 | 3.829 |
| dm-plane-reference | 118.35 | 101.10 | 4.010 |
| pwfs-dm-planes | 103.74 | 94.46 | 3.807 |

All sampled camera pixels matched at frame seven. The largest relative
CPU errors were 1.08 × 10⁻⁶ for photon rate and 2.23 × 10⁻⁶ or less for
the relay. CUDA products matched exactly. Warmed allocation probes
recorded zero bytes on host and device.

In the earlier paired experiment, changing just the optical-reference
relay plans after both CPU changes reduced median relay time from
32.65 to 17.27 ms and frame time from 114.06 to 97.95 ms. The 526 ms
plan search pays back after about 35 frames at that relay saving.
This estimate excludes other FFT searches and depends on the host.

To isolate wisdom reuse, prepare a single 480² ComplexF32 propagation
with a 240² uniform entrance after warming compilation at 16². Forget
in-memory wisdom before each preparation. The initial search and graph
setup took 520.85 ms. The first setup in a second process with the saved
3,601-byte file took 2.60 ms. Before stepping, clear wisdom again,
import the file and request both in-place directions with MEASURE and
WISDOM_ONLY. Both succeeded and the propagated intensity summed to
240² within Float32 tolerance. Proper uses one disposable 1,843,200-byte
planning matrix for both directions at this size. The cache avoids the
search on later runs. The selected plan determines execution time.

## Production Pyramid profiling

[CUDA #427](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/427)
uses the production profile from adaptive-optics-simulations e849bfd,
AOS 6197866e, Proper ccd3e31 and AOC 8ab9395 with the environment above.
Use `gpi2/simulation/definition.yaml` for production and keep the 240²
pupil, 960² diffraction grid and all 24 physical tilts. For standalone
reproduction run the following in the simulations repository on each
revision with a fresh output directory.

```bash
export JULIA_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1
export GPI2_PLANT_BACKEND=cuda GPI2_PLANT_MIN_FRAMES=120 GPI2_PLANT_WARMUP=12
taskset -c 8-15 julia --startup-file=no --project="$environment" \
    tools/benchmark-gpi-cuda.jl "$work"
```

A baseline CUPTI trace over ten warmed captures recorded 20 launches
each of two cuFFT kernels averaging 639.52 and 517.23 µs. That totals
2.31 ms per frame. Mask multiplication took 546 µs, input construction
258 µs and intensity reduction 260 µs. Use these durations for attribution
only. The separate event timing gave 3.28 ms for the Pyramid node.

The first transform now covers 240 columns per tilt. The transpose
restores the 720 zero columns and the second transform mixes the whole
grid. The native 2-D inverse runs on transposed planes. Restoring axes
in the intensity write avoids transposing 24 complex planes back. The
additional ComplexF32 input occupies 42.1875 MiB alongside the original
168.75 MiB stack, excluding cuFFT work areas. Only the measured 960²
grid with 240 pupil samples, 24 points, Float32, compute capability 8.6
and 5 MiB L2 selects this default. Explicit layout tuning still searches
the original native and two-transpose alternatives.

For the paired comparison prepare two systems in one process. Force
the original CUDA batch policy using a local preparation override for
the control and use the new default for the other. Use the cycle and
reset checks from replay.jl. Alternate which system goes first in six
rounds of 120 completed frames each. Median times below are in ms.

| Round | Native | Packed forward |
| --- | ---: | ---: |
| 1 | 3.3524 | 3.0766 |
| 2 | 3.3529 | 3.0778 |
| 3 | 3.3576 | 3.0614 |
| 4 | 3.3557 | 3.0735 |
| 5 | 3.3689 | 3.0922 |
| 6 | 3.3528 | 3.0996 |

The median of medians decreased from 3.354 to 3.077 ms (8.3%) on
the shared host. The seventh camera frame matched the saved native
frame exactly and relative photon-rate error was 6.25 × 10⁻⁸.
Allocation probes recorded zero warmed host and device bytes.

## Centered CPU Pyramid rate workspace

[CPU #426](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/426)
uses the same production workload with `GPI2_PLANT_BACKEND=cpu`.
In a 16-frame Julia Profile run including C frames, 3,010 of 4,521
samples included FFTW, with 1,016 at the second forward axis and 1,778
at the inverse. Another 714 samples included the focal mask multiply.
Splitting the second axis into strips gave inconsistent results. Instead,
the centered CPU rate graph applies the mask and inverse in place. It
clears the previous inverse before writing the modulated pupil. This
saves one 960² ComplexF32 plane (7,372,800 bytes) for this case. Full
sensors retain their diagnostic planes and uncentered propagation
retains separate storage for the spectrum shift.

With the CUDA change merged at 389a99d3, prepare two CPU graphs in a
single process, disabling spectrum reuse for the control only. Give
both the same changing commands, check the first twelve camera and
photon-rate arrays for exact equality, reset and check the saved
seventh frame. Both variants passed with zero warmed host allocation
bytes. Alternate execution order across ten rounds of ten frames each.

| Round | Separate planes (ms) | Shared plane (ms) |
| --- | ---: | ---: |
| 1 | 169.62 | 124.33 |
| 2 | 148.69 | 136.34 |
| 3 | 150.05 | 120.77 |
| 4 | 145.38 | 141.34 |
| 5 | 201.26 | 137.29 |
| 6 | 156.81 | 138.01 |
| 7 | 151.26 | 123.18 |
| 8 | 189.45 | 131.55 |
| 9 | 151.76 | 135.60 |
| 10 | 149.72 | 123.48 |

The median of round medians fell from 151.51 to 133.58 ms. Other simulations
shared the housekeeping cores and memory bandwidth. Separate node probes
even reversed direction (153.21 to 162.27 ms). The scratch saving is
fixed. The observed frame timing benefit depends on contention and
does not predict isolated latency.

## CUDA Pyramid input and output callbacks

For #434 and #435 use simulations e849bfd. The replay script reads the
production definition directly and uses the generated optical-validation
definition for the other three graphs. The baseline was AOS a7c3ec2b
and Proper ccd3e31. The candidate included Proper e0b6411 and the
CPU scratch experiment in #436. Neither changes the CUDA operators.
Use the reproduction commands above with CPUs 8–15 and CUDA 13.5.
These are warmed timings. Callback compilation, plan creation and
capture take place during setup.

| Graph | CUDA frame before → after (ms) | Pyramid before → after (ms) | Relay before → after (ms) |
| --- | ---: | ---: | ---: |
| production | 2.946 → 2.616 | 2.717 → 2.429 | absent |
| optical-reference | 3.406 → 3.136 | 2.686 → 2.416 | 0.513 → 0.514 |
| dm-plane-reference | 3.711 → 3.307 | 2.678 → 2.410 | 0.787 → 0.672 |
| pwfs-dm-planes | 3.410 → 3.118 | 2.682 → 2.412 | 0.546 → 0.474 |

Node probes are separate from complete frames. Even unchanged relay
times moved between runs. In the baseline optical-reference trace,
32 transforms at 480² accounted for about 392 µs per frame. See
[Proper #9](https://github.com/DarrylGamroth/Proper.jl/issues/9).
All four reset checks passed. Seventh-frame camera pixels and relay
products matched exactly. Maximum photon-rate relative error was
6.09 × 10⁻⁸. Warmed frame allocation checks returned zero host and
device bytes.

At 960² × 24, input fusion skips a write and read of the 240-column
packed pupil (84.375 MiB). Storing real intensities instead of complex
fields halves the inverse output and reduction input traffic, saving
another 168.75 MiB. These are logical byte counts, excluding the
binding table, tilt factors and cache effects. The tradeoff is an
additional 84.375 MiB real workspace and 64 bytes of bindings.

[Endpoint replay](../../../cuda/pyramid_endpoints.jl) rotates four
captures for 33 rounds. All four share the mask callback. Poisoning the
output, real planes and packed columns and changing the operating weights
between launches gave a maximum relative error below 8.74 × 10⁻⁸
against separate modulation and detection.

| Input | Mask only (µs) | Add load | Add intensity | Both |
| --- | ---: | ---: | ---: | ---: |
| Sampled complex field | 2748 | 2699 | 2587 | 2545 |
| Amplitude and phase | 2684 | 2624 | 2486 | 2423 |

At 768² × 16, 101 rotating synthetic event trials gave 1182, 1178,
1113 and 1103 µs respectively. Keep only the intensity callback for
that tuned geometry. The smaller standalone input effect there does
not justify a new default.

For a paired check, prepare separate graph owners in one process.
When constructing each packed workspace, keep the mask handle and
replace either endpoint handle with `nothing` for its control. Use
identical commands, verify the seventh products, warm 11 cycles and
rotate execution order for 121 synchronized cycles per owner. The two
intermediate production cases took 2.844 ms with load alone and 2.697 ms
with intensity alone. All sampled cameras matched the recorded baseline.

| Graph | Mask only (ms) | Both endpoints (ms) | Time saved |
| --- | ---: | ---: | ---: |
| production | 2.897 | 2.637 | 9.0% |
| optical-reference | 3.390 | 3.115 | 8.1% |
| dm-plane-reference | 3.597 | 3.368 | 6.4% |
| pwfs-dm-planes | 3.306 | 3.097 | 6.3% |

## Clearing consumed CPU inverses

For #436 the centered rate path writes zero instead of the normalized
complex sample while accumulating its intensity. The first point still
initializes the plane. A 960² ComplexF32 plane with 24 tilts avoids
23 subsequent fills (161.72 MiB of logical writes per frame). This
does not reduce the allocated workspace. The separate diagnostic and
uncentered planes retain their normalized values.

The same separate-process comparison as above on the shared housekeeping
cores produced the following medians. CPU load varied considerably.

| Graph | CPU frame before → after (ms) | Pyramid before → after (ms) | Relay before → after (ms) |
| --- | ---: | ---: | ---: |
| production | 458.05 → 498.60 | 484.54 → 636.28 | absent |
| optical-reference | 524.92 → 713.26 | 441.71 → 543.27 | 46.92 → 46.75 |
| dm-plane-reference | 546.44 → 588.41 | 474.02 → 478.37 | 63.69 → 59.26 |
| pwfs-dm-planes | 629.04 → 495.76 | 540.86 → 499.91 | 48.56 → 48.41 |

All reset checks passed with zero warmed host allocation bytes. The
seventh camera and relay products matched exactly, with maximum
relative photon-rate error below 1.05 × 10⁻⁷ across processes.

For a paired production comparison, use the same prepared graph with
a process-local switch forcing `reuse = false` for the control. Reset
before comparing the seventh camera and photon rates. Both were exactly
equal. Alternating 24 individual pairs gave 450.75 → 442.02 ms for the
frame and 430.28 → 384.72 ms for the Pyramid node. The median individual
frame ratio was 1.035, so that run alone was inconclusive.

Repeating on CPU 12 with ten alternating rounds of six frames per
variant gave 404.41 → 399.08 ms for the median of round medians.
The median paired round ratio was 0.975. The memory pass saving is
deterministic. The small frame improvement depends on load.
