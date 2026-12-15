# Masked live screens on the fitted SPIDERS replay

The experiment uses the three wavelength anchors and the two chopping
states of the fitted self-coherent camera (SCC). Each path has two live
screens bracketed by fixed multipliers. In each case every nonzero sample
of the second multiplier lies in rows and columns 224–290 on the 512²
centered grid. Preparation finds these coordinates from the coefficients
at field precision. The implementation has no instrument or grid constants.

## Work and storage

For input X and interpolation matrix K, the active region Y × Z uses
`real(K[Y, :] * X * transpose(K[Z, :]))`. All input samples contribute.
The two matrix products retain their original order. The screen update
applies the first mask, phase, optional attenuation and final mask in
the same order. Every sample outside the rectangle is overwritten with
zero. The power reduction, diffraction grids, wavelength weights and
detector sampling are unchanged. Intermediate checkpoints can prevent
fusion. The reduction in work assumes finite optical intermediates.
Evaluation outside the transmitting rectangle cannot report overflow
there. The graph still validates its live inputs.

One optical sample maps the 72² entrance OPD and attenuation once each
and three different 128² mirror maps. For output side N and input side m
the two GEMMs use Nm² + N²m complex multiply-accumulates. Reducing N from
512 to 67 takes the sum from 168,886,272 to 6,358,032. Counting one
ComplexF32 and one Float32 output write per mapped sample gives 73.72 MiB
fewer logical writes per five-midpoint exposure. Hardware counters measure
cache and device traffic separately.

| Interpolation and resampling storage per SCC owner | Bytes |
| --- | ---: |
| Original independent arrays, derived from sizes | 34,432,512 |
| Shared scratch, separate full-grid passes | 8,331,776 |
| Shared scratch, fused bounded maps | 6,771,160 |

The original count uses three screens of each input size. Each owns
m² + 512m + 512² complex samples and 512² real samples. Six resamplers
each own a 512² complex temporary. The [driver](../../../cuda/instruments/masked_screens.jl)
counts distinct arrays in the new workspaces, including the compact
interpolation matrices, the full-grid reference scratch and the two
retained entrance maps. The 80.3% storage reduction applies to these
arrays only. It excludes the original prescription, fields, FFT plans,
other device buffers and allocator pools.

## Warmed replay

The `separate` control executes the original full-grid passes with shared
scratch. The `dense` control fuses the masks and live screen at full size.
The `bounded` variant also restricts interpolation. Both controls are
benchmark-only. The three captures use the same input buffers, products,
FFT plans, downstream resampling and detector state. This comparison
isolates the two computational changes and gives no separate latency
estimate for scratch reuse.

| Captured SCC | Separate | Dense | Bounded | Separate → bounded |
| --- | ---: | ---: | ---: | ---: |
| Fringed median | 2.580 ms | 2.560 ms | 2.457 ms | −4.78% |
| Unfringed median | 2.409 ms | 2.398 ms | 2.288 ms | −5.03% |
| Fringed p95 | 2.612 ms | 2.600 ms | 2.527 ms | |
| Unfringed p95 | 2.633 ms | 2.621 ms | 2.509 ms | |
| Kernel nodes per sample | 445 | 433 | 430 | −15 |

The [camera runs](cameras.csv) used eight rotating blocks of 16
synchronized replays per variant. The bounded variant won all eight
blocks against both controls in each chopping state. Median paired
savings from fusion alone were 21.5 and 9.7 µs. Restricting the two
matrix products saved another 103.2 and 111.7 µs respectively. This
accounts for most of the improvement. The 15 fewer captured kernels
per camera sample imply 75 fewer kernel nodes over five midpoints.
The enclosing graph submissions are unchanged.

## Five-midpoint exposures

| Variant | Median | p95 | Faster than separate |
| --- | ---: | ---: | ---: |
| Separate passes | 29.674 ms | 31.417 ms | — |
| Fused, dense interpolation | 29.422 ms | 31.184 ms | 32 of 48 blocks |
| Fused, bounded interpolation | 28.818 ms | 30.727 ms | 45 of 48 blocks |

The [six completed sweeps](exposures.csv) covered all six starting
orders. Each sweep warmed every variant for 16 exposures, then rotated the
starting variant across eight blocks. Each visit exercised both chopper
phases before eight timed exposures. Medians and p95 use all 384 times
per variant. The clocked replay includes the source, both camera graphs,
detector integration, readout and callbacks. It excludes transport, RTC,
frame downloads and pacing.

The bounded path reduced median time by 2.88% and had a lower median
than the separate control in every sweep. The median of the 48 paired
block savings was 0.778 ms, with the middle half between 0.438 and
1.184 ms. Against dense fusion the bounded path won 39 of 48 blocks.
Even with these gains the simulation exceeds the 10 ms exposure period.

All 774 checks passed in the [repeat driver](sweeps.jl). Against the CPU
at matching midpoints the maximum image and flux errors were
5.20 × 10⁻⁶ and 2.70 × 10⁻⁶. Checks cover pupil inputs, mirror commands
at 4 and 10 ms, both chopper states, partially accumulated exposure reset
and replay through separate and combined graph submissions.

### Allocation and monitoring limits

All 144 timed blocks of the completed exposure sweeps recorded zero
Julia host bytes and zero CUDA allocator bytes. Four additional attempts
stopped on the original allocation assertion. The initial run stopped
in block one on the separate control. The [repeat log](activity.csv)
records two interruptions on dense fusion and one on bounded fusion.
All four readings were 288 host bytes and zero device bytes. Each
interrupted order was rerun from the start. No partial timing blocks
were included. These readings resemble the previously
[profiled background allocation](../2026-12-14-spiders-optics/README.md#numerical-and-allocation-checks).
No allocation stacks were collected here, so their source remains
unconfirmed and uninterrupted zero host allocation is unproven.

Polling compute clients every 250 ms showed only the benchmark in all
1,641 samples of the first run and 1,988 of the repeat. Of these, 203
were in the completed sweeps, at most 262 ms apart. Short-lived jobs can
escape sampling. GPU telemetry sampled every 500 ms showed median SM
clocks from 1,965 to 1,995 MHz during the completed sweeps.

## Device traffic

Nsight Compute measured one captured fringed sample per variant using
the second optical probe. One pass per kernel collected time, L2 bytes,
DRAM reads and DRAM writes. The report includes all 1,308 kernel nodes
in order. Timing comparisons above ran separately, outside the profiler.

| Region | Nodes | L2 | DRAM read + write |
| --- | ---: | ---: | ---: |
| Affected, separate | 44 | 220.98 MiB | 80.25 MiB |
| Affected, dense | 32 | 172.13 MiB | 85.51 MiB |
| Affected, bounded | 29 | 41.91 MiB | 11.87 MiB |
| Full SCC, separate | 445 | 2,614.81 MiB | 688.37 MiB |
| Full SCC, dense | 433 | 2,565.57 MiB | 692.18 MiB |
| Full SCC, bounded | 430 | 2,435.06 MiB | 619.65 MiB |

The [affected kernels](nodes.csv) include both entrance interpolations,
the three entrance updates between copying the entrance and reducing
power, and three DM updates from the first propagation unpack through
the next FFT pack. Include that pack because the separate control applies
the last mirror mask there. The smaller mirror GEMMs also avoided three
split-K reductions. The remaining 401 nodes had [total byte counts](traffic.csv)
within 0.1% between separate and bounded. Full-grid fusion reduced L2
traffic but DRAM traffic was slightly higher in this profile. Bounded
interpolation plus fusion reduced L2 and DRAM traffic by 81.0% and
85.2% in the affected kernels and by 6.9% and 10.0% across the camera.
These are single observations with uncontrolled clocks and caches.

## Numerical validation

All 125 camera checks passed. The CPU reference runs the ordinary
full-grid operations, separate branches and scalar image filters.
The camera test also compares prepared CPU images with this reference,
poisons CUDA field and image destinations, changes live inputs on three
probes, checks reset and exercises both chopping states. Maximum
[relative errors](errors.csv) for the bounded CUDA path were 5.70 × 10⁻⁶
for complex fields, 5.22 × 10⁻⁶ for images and 2.58 × 10⁻⁶ for total
flux. The [signed difference](fringe.csv) of the two images in the
fitted region had relative L₂ error at most 5.53 × 10⁻⁶. Restricting
the GEMM output can change its reduction schedule and rounding.

Review uncovered a mismatch in the test helper that rebuilds the schedule
to force paired FFTs. It could feed a 5 × 4 shared entrance map to a
phase operation expecting an 8 × 8 field. The production scheduler already
selected the masked operation. All schedules now take both the screens
and transforms from the same workspace. The original reproducer matched
the ordinary CPU field after the fix. The timings and hardware counters
predate this change to preparation. The measured kernels are unchanged.

After review, the compiled-path selectors passed all 4,665 CPU and
7,129 CUDA checks. A separate Float32 CPU check rebuilt all three
controls from the fitted model with nonzero OPD and attenuation. Maximum
relative errors against ordinary traversal were 2.26 × 10⁻⁷ for the
complex fields and 2.11 × 10⁻⁷ for the images.

Coverage includes asymmetric complex interpolation, off-center rectangular
masks on even and odd grids, Float32 and Float64, nonzero imaginary transmission at the
boundary, checkpoints, stale scratch, live changes, invalid inputs,
captured replay and reset. All 48 timed camera blocks measured zero
host and CUDA allocator bytes.

## Reproduction

AOS `main` started at `3d890bfadcf630b3901e57142f1e1b1100637fb8`
in `/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl`. The earlier
FFT pair experiment was untracked and remains separate. The instrument checkout was
`3e36e2ff76e769e8b222b9cccb876d666fcd3437` with unrelated edits.
The fitted no-ghost `sky.yaml` SHA-256 was
`368a09a2755b61a10175a9422bad935c8e374239b7aacf1fec9dc1bc75129eef`.

Use the [CUDA instrument environment](../../../cuda/instruments/Project.toml)
pointed at this checkout, with the [fitted inputs](../2026-12-14-prepared-optics/README.md#reproduction).
Julia 1.13.5, CUDA.jl 6.6.0, GPUCompiler 2.29.0, Proper 0.4.6,
AdaptiveOpticsSimPipeWireHIL 0.6.1, PipeWireAORTC 0.9.0, GeForce RTX 3080
10 GiB and NVIDIA driver 620.70.06. The package requires Julia 1.13 and
excludes LTS 1.10. Use one Julia thread and one BLAS and FFT thread.

```sh
sim=../adaptive-optics-simulations
results=benchmarks/results/platform/2026-12-14-masked-screens
export OPENBLAS_NUM_THREADS=1
jl=(julia --startup-file=no -t1 --project="$envdir")
"${jl[@]}" -e '
    using AdaptiveOpticsSim, Test, Proper, LinearAlgebra, YAML, FITSIO, FFTW
    import AdaptiveOpticsSim.Backends
    Backends.set_fft_provider_threads!(1)
    include("test/proper/compiled_paths.jl")'
"${jl[@]}" test/cuda_compiled_paths.jl
"${jl[@]}" benchmarks/cuda/instruments/masked_screens.jl cuda "$sim"
"${jl[@]}" "$results/sweeps.jl" cuda "$sim"
```

For [counter collection](counters.jl), Nsight Compute 2026.3.1 issued
the expected uncontrolled clock and cache warnings. CUDA.jl reported
the profiler's system `libnvperf_target.so` during this run. All three
profiled outputs passed the image comparison after graph replay.

```sh
ncu --clock-control none --cache-control none --profile-from-start off \
    --graph-profiling node --kernel-name-base function \
    --metrics gpu__time_duration.sum,dram__bytes_read.sum,dram__bytes_write.sum,lts__t_bytes.sum \
    --export screens "${jl[@]}" "$results/counters.jl" cuda "$sim"
ncu --import screens.ncu-repz --csv --page raw --print-units base --print-kernel-base function
```
