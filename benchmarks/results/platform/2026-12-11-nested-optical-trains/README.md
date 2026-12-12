# Nested optical train verification

Two Fresnel drifts (745 m and 5,001 m) followed by Fraunhofer propagation were
run explicitly and as a train containing a nested two-stage suffix. The
480 × 480 ComplexF32 fixture used a fixed random field at 800 nm. Both
arrangements produced bitwise-identical complex fields and images on each
backend. The image path invoked the terminal Fraunhofer intensity method.

## Work per warmed output

| Observation | Explicit | Nested |
|---|---:|---:|
| CPU full-plane Julia matrix copies | 4 | 4 |
| AMDGPU compute launches | 22 | 22 |
| AMDGPU device-to-device copies | 4 | 4 |
| AMDGPU host-to-device or device-to-host transfers | 0 | 0 |
| AMDGPU stream synchronizations | 3 | 3 |
| AMDGPU device allocations | 0 | 0 |

Counts apply to each destination separately. ROCprofiler recorded the same
ordered dispatches for both forms. Each Fresnel drift copied the incident
field into FFT scratch and the result to its destination. HIP implemented
each copy with one copy-kernel dispatch, giving 26 GPU dispatches in total.
The CPU probe checked Julia matrix-copy calls, offsets, lengths, and storage
identities for five repetitions. Arithmetic and FFTW's internal memory traffic
are outside that count.

## Warmed host allocations

The original explicit 480² calculation allocated 656 Julia heap bytes per
AMDGPU output. The profile identified temporary rocFFT input-pointer arrays,
work-buffer setup and inverse-transform scaling. Propagation workspaces now
retain rocFFT submission resources and normalize the inverse transform on the
device. The number of dispatches and copies per output stayed the same.

CPU recorded zero bytes in all 256 calls per output. With stock AMDGPU.jl
2.9.2, 255 of 256 nested complex-field calls and all 256 nested intensity
calls recorded zero. One complex-field call recorded 112 bytes. Forcing a
memory-pool statistics refresh reproduced 112 bytes for either output.
Allocation stacks led to AMDGPU's eager-GC pool lookup and HIP attribute
queries. A separate copy of the same dependency with the previously tested
pool-query patch recorded zero in all 256 calls per output and for both forced
refreshes with eager GC enabled.
The package continues to use its declared AMDGPU compatibility range.

## Numerical comparison with explicit CPU propagation

These maxima cover 64 × 64 and 480 × 480 fields, with execution alternating
between two AMDGPU streams. Field and image errors are relative L₂ norms.
Flux error is relative to the incident sum of squared field amplitudes.

| Precision | Complex field | Image | Total flux |
|---|---:|---:|---:|
| Float32 | 5.08 × 10⁻⁷ | 5.66 × 10⁻⁷ | 4.24 × 10⁻⁷ |
| Float64 | 1.17 × 10⁻¹⁵ | 1.19 × 10⁻¹⁵ | 2.23 × 10⁻¹⁶ |

The [train regression](../../../../test/fraunhofer_intensity.jl) also covers
left and right nesting, changed input values, odd-pupil centering, and a
rectangular precision-changing stage. The [FFT layout tests](../../../../test/amdgpu/fresnel_fft.jl)
exercise both native and transposed FFTs on alternating streams.

## Native optical train graph

These measurements describe the stream and capture comparison through
`fe5e8824`. The [plan-only results](#plan-only-construction-and-mandatory-gpu-capture)
below cover the current GPU policy. To reproduce the original stream
comparison, use that earlier revision.

The original graph regression counted calls
to the first drift of a two-drift relay in stream execution. On CPU and AMDGPU
the relay ran once per frame, including after reset. Its output array fed both a
Fraunhofer field branch and a −320 m Fresnel drift followed by a Fraunhofer
intensity branch. Reset preserved the incident samples, cleared the output
buffers in place and reproduced both products on replay. Separate graph
preparations reused coefficients and owned independent FFT scratch. The test
counter is a host side effect, so only the native stages enter capture. The
AMDGPU replay checked changing inputs, delayed publication, pending tickets
and reset with all three native nodes recorded.

The 480 × 480 measurement used uninstrumented stages, 3 mm sampling and an
800 nm wavelength. All three outputs agreed exactly with explicit propagation
on the same backend in both stream and captured runs. Relative errors below
compare the AMDGPU results with explicit CPU calls. The last column gives
the largest relative flux error across the three AMDGPU outputs against
the incident sum of squared amplitudes.

| Precision | Relay field | Science field | Sensor intensity | Total flux |
|---|---:|---:|---:|---:|
| Float32 | 4.50 × 10⁻⁷ | 5.10 × 10⁻⁷ | 6.98 × 10⁻⁷ | 8.21 × 10⁻⁸ |
| Float64 | 1.01 × 10⁻¹⁵ | 1.17 × 10⁻¹⁵ | 1.46 × 10⁻¹⁵ | 5.55 × 10⁻¹⁶ |

### Completion and capture

ROCprofiler counted HIP stream synchronizations for consecutive warmed
frames. The baseline was the synchronous adapter in `9a661063`.

| AMDGPU execution | Waits per frame | Compute dispatches, Float32 / Float64 | Device copies |
|---|---:|---:|---:|
| Five standalone `propagate!` calls | 5 | 36 / 32 | 6 |
| Original stream graph | 6 | 36 / 32 | 6 |
| Stream graph with deferred completion | 1 | 36 / 32 | 6 |
| Captured replay | 1 | 36 / 32 | 6 |

Ordinary ROCArray copies used `hipMemcpyWithStream`, which rejected capture.
The prepared graph now uses asynchronous packed copies. With those copies
counted as the same operation, the order of device work was identical in all
four cases. There were no host transfers. Captured replay issued a single
`hipGraphLaunch` per frame. The first ordinary graph step after sharing input
and coefficient buffers with the task stream incurred six additional waits.
The CPU probe counted five no-op completion calls for standalone propagation,
zero during graph submission and one on ticket completion.

For each precision all 256 CPU and captured AMDGPU steps allocated zero host
bytes. The ordinary AMDGPU stream had 255 zero-byte steps and one 112-byte
pool refresh per precision. Neither mode allocated device memory. Forcing
a pool refresh on stock AMDGPU.jl 2.9.2 reproduced 112 host bytes in both
modes. With the isolated pool-query patch and eager GC enabled, all 256
frames per mode and precision and each forced refresh used zero host bytes.

A separate 16 × 16 Float32 stream test initially
recorded 96 bytes. The same test passed on rerun. Neither 256 further steps
nor allocation profiling reproduced that result, so its cause is unresolved.

## Plan-only construction and mandatory GPU capture

The [paired benchmark](preparation.jl) uses the same 480 × 480 two-branch
graph in both cases. The eager builder prepares models to describe each
node, then graph preparation creates its own workspaces. The plan-only
builder passes output metadata to the next stage and retains only optical
coefficients. On an accelerator, any graph containing an optical train now
requires capture of the entire frame. Unsupported stages or an explicit
stream policy fail preparation. CPU graphs use ordinary stream execution.

The table compares eager → plan-only medians from 15 pairs per precision
and backend. Declaration includes the coefficients. Total preparation
includes declaration, graph binding and, on GPU, warm-up and capture.
Allocation columns cover total preparation. Each case ran twice before
sampling, then the order alternated. Full Julia collection and device
synchronization preceded each sample. The timed region included completion.
The [raw summaries](preparation.csv) include quartiles and host allocation
counts. Device counters measure requests to the Julia GPU package allocators
and exclude private driver reservations.

| Backend | Precision | Declaration ms | Total ms | Host bytes | Device bytes | Device allocations |
|---|---|---:|---:|---:|---:|---:|
| CPU | Float32 | 9.666 → 9.072 | 11.027 → 8.899 | 37,879,656 → 23,127,064 | — | — |
| CPU | Float64 | 9.134 → 8.508 | 10.339 → 9.806 | 75,696,832 → 46,198,000 | — | — |
| CUDA | Float32 | 0.291 → 0.183 | 0.883 → 0.778 | 176,528 → 142,960 | 42,001,008 → 27,255,408 | 27 → 19 |
| CUDA | Float64 | 0.456 → 0.376 | 10.046 → 9.192 | 225,344 → 187,296 | 79,807,712 → 50,316,512 | 27 → 19 |
| AMDGPU | Float32 | 48.169 → 24.278 | 102.773 → 65.833 | 194,032 → 144,864 | 56,238,704 → 32,277,104 | 60 → 35 |
| AMDGPU | Float64 | 43.628 → 24.199 | 99.336 → 87.137 | 242,496 → 188,800 | 112,477,408 → 64,554,208 | 60 → 35 |

The allocation reductions are more stable than the timings. At 480² each
Float32 complex plane occupies 1,843,200 bytes. The GPU builders avoid eight
such planes on CUDA and thirteen on AMDGPU, where the transposed FFTs also
have a spectrum buffer. The live graph retains its FFT resources and
intermediate fields. The comparison measures construction, so it does not
establish a replay speedup.

### Replay and precision

The [graph tests](../../../../test/optical_train_graph.jl) change the incident
samples, exercise delayed publication, refuse reset during a pending ticket,
and verify that reset preserves output addresses. The CPU-only counter
confirms one shared relay per frame. Both GPUs reject that host side effect.
On the native path all three nodes were captured. For each precision the
relay field, science field and sensor intensity were bitwise identical to
explicit propagation on the same backend, including after reset and garbage
collection.

Each backend and precision recorded zero host and device allocations in
256 warmed steps. Nsight Systems counted one `cuGraphLaunch` and one
`cuEventSynchronize` inside each frame. It also recorded a context
synchronization after `cuProfilerStop`, outside the frame. ROCprofiler
counted one `hipGraphLaunch` and one `hipStreamSynchronize`. No host
transfers occurred. CUDA executed 32 kernels in each precision and AMDGPU
executed 42 in Float32 and 38 in Float64. Each trace contained six device
copy kernels and exactly three Fresnel transfer multiplications, two in
the shared relay and one in the sensor branch.

For the 480² CUDA run, maximum relative L₂ error against explicit CPU
propagation over the three products was 1.19 × 10⁻⁵ in Float32 and
2.18 × 10⁻¹⁴ in Float64. Maximum relative flux errors were 2.74 × 10⁻⁷
and 8.89 × 10⁻¹⁶. The AMDGPU results match the earlier table. In a separate
Float32 diagnostic, copying the CPU Fresnel transfer coefficients to CUDA
reduced the relative relay error from 1.19 × 10⁻⁵ to 5.37 × 10⁻⁷.
The ordinary and captured CUDA paths agreed exactly. This measurement
predates the coefficient change below.

At 640² in Float64 the RTX 3080 required 6,553,600 bytes of work storage
per cuFFT transform. The previous inverse execution allocated that amount
per call. The [CUDA regression](../../../../test/cuda/optical_train.jl)
checks that preparation retains the work area, warmed propagation and
replay allocate nothing, and reset plus collection preserve the recorded
result. A plan may need no work area at other sizes or on other hardware.

The original standalone CUDA intensity path still allocated 512 host bytes
after the copy and FFT changes. Allocation samples showed the captured scale
closure being boxed during kernel argument conversion. Passing the scalar
amplitude scale directly removed those allocations. In one earlier AMDGPU
run, five standalone Float64 checks each observed 64 host bytes. The same
checks passed on rerun and 64-call allocation probes at four sizes did not
reproduce it. Its cause remains unresolved.

The separate [CUDA grouped wait test](../../../../test/cuda/prepared_wait.jl)
sometimes observed 112 host bytes after other GPU tests. Profiling located
the allocations in Julia event processing during cooperative polling.
A completed warm-up ticket can skip that path. The test now requires a
pending ticket during both warm-up and measurement, with the same zero-byte
limit on the measured wait.

### Reproduction

Use Julia 1.13.4 with this checkout in the active environment, one Julia
thread and one BLAS thread. The GPU projects used CUDA.jl 6.6.0, CUDA runtime
13.5, cuFFT 12.5.0 on a GeForce RTX 3080 and AMDGPU.jl 2.9.2, ROCm 7.2.1 on
a Radeon 680M with `HSA_OVERRIDE_GFX_VERSION=10.3.0`. The sibling archive
`aos-plan-only-20261211-x6cdK4fb` holds the local environment wrappers,
coefficient diagnostic, allocation profiles, Nsight Systems reports and
ROCprofiler traces.

```sh
script=benchmarks/results/platform/2026-12-11-nested-optical-trains/preparation.jl
julia --project=. --threads=1 "$script" cpu 15
julia --project=test/cuda --threads=1 "$script" cuda 15
julia --project=test/amdgpu --threads=1 "$script" amd 15
```

## Fresnel coefficient precision

The [transfer builder](../../../../src/optics/fresnel.jl) evaluates
h(k) = exp(−iπ λ z k² / (N Δx)²) once per axis bin and forms
H(k, ℓ) = h(k) h(ℓ). CPU and CUDA use Float64 arithmetic through the
complex product, then store it in the field precision. The temporary axis
and transfer plane live on the selected backend. Replay uses the same
stored plane and FFT resources as before.

The [regression tests](../../../../test/optical_train_graph.jl) use
[direct Fourier sums](../../../../test/layered_fresnel.jl) at 256-bit
precision on 15² and 16² grids. They start from the same represented
samples, pitch and wavelength as the plan. On both CPU and CUDA, seven
Float32 checks failed at `ccc21a6d` and all 20 checks across both precisions
passed after the change. On the 16² grid the relative Float32 relay error
fell from 4.18 × 10⁻⁵ to 2.01 × 10⁻⁷ on CPU and from 4.33 × 10⁻⁵ to
2.85 × 10⁻⁷ on CUDA.

For the 480² replay, a separate NumPy 2.2.4 calculation used extended
precision (64-bit significand), signed FFT frequencies, the total drift
distance to each branch, and a direct centered Fourier matrix for the
focal planes. The [errors](fresnel-errors.csv) are relative L₂ norms.
The flux column gives the largest relative deviation from incident power
across the two fields and the sensor image.

| Backend | Precision | Relay field | Focal field | Sensor image | Flux |
|---|---|---:|---:|---:|---:|
| CPU | Float32 | 3.19 × 10⁻⁷ | 3.55 × 10⁻⁷ | 4.97 × 10⁻⁷ | 2.32 × 10⁻⁷ |
| CUDA | Float32 | 4.39 × 10⁻⁷ | 4.93 × 10⁻⁷ | 7.29 × 10⁻⁷ | 2.23 × 10⁻⁷ |
| CPU | Float64 | 3.08 × 10⁻¹⁴ | 3.08 × 10⁻¹⁴ | 7.69 × 10⁻¹⁵ | 9.45 × 10⁻¹⁶ |
| CUDA | Float64 | 3.08 × 10⁻¹⁴ | 3.08 × 10⁻¹⁴ | 7.72 × 10⁻¹⁵ | 8.93 × 10⁻¹⁶ |

The [paired timings](fresnel-preparation.csv) compare the original and
separable builders in the same process. Each entry is the median of 15
alternating pairs after two warm-ups, with collection before timing and
device completion inside the measurement. The single plan uses 5001 m.
Total preparation includes all three drifts, graph binding and CUDA capture.

| Backend | Precision | Single plan, ms | Total preparation, ms |
|---|---|---:|---:|
| CPU | Float32 | 3.088 → 0.153 | 9.732 → 2.847 |
| CPU | Float64 | 3.521 → 0.240 | 13.820 → 5.377 |
| CUDA | Float32 | 0.073 → 0.081 | 0.823 → 0.831 |
| CUDA | Float64 | 0.131 → 0.083 | 10.303 → 9.583 |

The CUDA Float32 plan cost about 8 μs more. The GPU was shared, and the
interquartile ranges for total CUDA preparation overlap in both precisions.
The wider temporary axes added 17,280 device bytes across the three
Float32 plans and 11,520 bytes in Float64. The allocation count stayed
at 19 for graph preparation.

All three CUDA nodes were captured. Both backends and precisions matched
explicit propagation bit for bit, including after reset and collection.
Each 256-step warmed run recorded zero host and device allocations.
Nsight Systems counted one graph launch, one event wait, 32 kernels
and no host transfers per frame in each precision. The 32 kernels include
six device copies and three Fresnel multiplications. The profiler's context
synchronization followed `cuProfilerStop`.
The sibling archive `aos-fresnel-coefficients-20261211-szZJA35L` holds
the paired harness, frame dumps, extended-precision calculation and traces.

### Mixed-precision Fresnel plans

At `1803eecb`, a Float32 field caused the plan to round a Float64 distance
of 5001.0002 m to 5001 m. The plan now promotes the supplied wavelength,
pitch and distance together to at least Float64 before computing the phase
scale. Field samples and transfer coefficients retain their storage type.
This preserves the precision supplied to the plan. Earlier rounding during
source or grid construction cannot be recovered.

The [tests](../../../../test/optical_train_graph.jl) vary each parameter
independently against the 256-bit reference. With Float32 pitch and
wavelength on a 16² grid, the relative L₂ transfer error for 5001.0002 m
fell from 1.11 × 10⁻⁵ to 2.10 × 10⁻⁸ on CPU and CUDA. With all three
parameters supplied in Float64, the CUDA relay field error fell from
1.23 × 10⁻⁵ to 2.93 × 10⁻⁷ on the same grid.

The 480² replay used a 0.003 m pitch, 800 nm wavelength and 5001.0002 m
second drift, all in Float64. Against the extended-precision reference
above, the largest relative error across both fields and the image on
CPU and CUDA was 7.27 × 10⁻⁷ with Float32 samples and 2.29 × 10⁻¹⁴ with
Float64 samples. Maximum relative flux errors were 2.31 × 10⁻⁷ and
9.31 × 10⁻¹⁶. Both precisions matched explicit propagation exactly on each
backend, including after reset. Each 256-step run of explicit propagation
and graph replay recorded zero host and device allocations. CUDA captured
all three nodes with one graph launch, 32 kernels and no host transfers
per frame. The sibling archive `aos-fresnel-params-20261211-VtblRBH2`
contains the reference calculations, replay harness and Nsight traces.

### Direct Fresnel writes in optical train graphs

Each graph drift now copies its input once into the field that feeds the
next stage or branch. The FFT and transfer multiplication run in place on
that field. This preserves shared inputs and removes three complex scratch
planes from the 480² replay above. Standalone `propagate!` retains its
scratch so callers can choose the destination at execution time.

Compared with `b53b8a5b`, Nsight Systems counted **29 instead of 32 kernels**
per captured CUDA frame in both precisions. Packed copies fell from six to
three. All other kernels ran in the same order. All three nodes were captured,
with one graph launch, one event wait and no host transfers per frame.

The relay field, science field and sensor image matched the saved baseline
bit for bit on each backend. Field and image errors are relative L₂ norms
against explicit CPU propagation. The last column gives the largest
relative difference in total flux between CUDA and CPU across those products,
with sums accumulated in extended precision.

| Precision | Relay field | Science field | Sensor image | Total flux |
|---|---:|---:|---:|---:|
| Float32 | 5.36 × 10⁻⁷ | 6.00 × 10⁻⁷ | 9.03 × 10⁻⁷ | 4.52 × 10⁻⁷ |
| Float64 | 9.48 × 10⁻¹⁶ | 1.06 × 10⁻¹⁵ | 1.41 × 10⁻¹⁵ | 3.14 × 10⁻¹⁷ |

Reset and garbage collection preserved replay results. Each 256-step run
allocated zero host bytes on CPU and CUDA and zero device bytes on CUDA.
The sibling archive `aos-fresnel-destinations-20261211-fSlSE1mx` contains
the replay harness, frame dumps, reference checks and traces.

## Fraunhofer precision and external propagation checks

The angular pitch Δθ = λ / (N Δx) uses the promoted physical parameters
with at least Float64 arithmetic. A Float32 field still uses ComplexF32
centering phases and FFT storage. The [regressions](../../../../test/fraunhofer_intensity.jl)
cover separate wavelength and pitch precision, direct Fourier sums, and a
source at 0.500000001 pixels. Rounding its wavelength to Float32 previously
selected zero shift. Single and batched imaging now select one pixel and
resolve the two sides of the boundary in a two-wavelength observation.

The [comparison](propagation.csv) used tilted, displaced Gaussian beams on
63² and 64² grids and the random 480² field above. All cases used 3 mm pitch
and 800 nm wavelength. Each 480² drift (745, 5001.0002 and −320 m) was
scaled by N / 480 for smaller grids. The relay includes the first two drifts.
The science branch focuses the relay and the sensor branch adds the last
drift before forming intensity.

The maxima below cover AOS CPU and captured CUDA against each Float64 CPU
reference. Field and image errors are relative L₂ norms. Flux is the
largest relative difference from the corresponding reference product.

| Reference | AOS samples | Relay field | Science field | Sensor image | Flux |
|---|---|---:|---:|---:|---:|
| HCIPy | Float32 | 5.65 × 10⁻⁷ | 6.44 × 10⁻⁷ | 1.37 × 10⁻⁶ | 1.09 × 10⁻⁶ |
| SPECULA | Float32 | 5.65 × 10⁻⁷ | 6.44 × 10⁻⁷ | 1.37 × 10⁻⁶ | 1.09 × 10⁻⁶ |
| HCIPy | Float64 | 8.43 × 10⁻¹⁴ | 1.22 × 10⁻¹³ | 8.69 × 10⁻¹⁴ | 8.88 × 10⁻¹⁶ |
| SPECULA | Float64 | 4.72 × 10⁻¹⁴ | 7.44 × 10⁻¹⁴ | 3.30 × 10⁻¹⁴ | 6.66 × 10⁻¹⁶ |

The [reference script](propagation.py) uses fixed coordinate and unit
conversions. It fits no phase, image translation or flux factor.

- [HCIPy](https://github.com/ehpor/hcipy/tree/a4f6ce55d49a2d58d9e7235edddaea9b7a20cb7c/hcipy/propagation)
  uses one transfer sample per frequency and no extra padding. We remove
  exp(ikz) from each drift and convert the unit-focal-length lens output
  from field density to AOS cell amplitudes, including the lens phase.
- [SPECULA](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/d36e8d20eb541b5d32341baba696fb295116b399/specula/processing_objects/atmo_propagation.py)
  supplies the Fresnel propagators and the DFT matrix for complex focus.
  Its full far-field step includes quadratic Fresnel phases. We use the DFT
  factor alone at z = N Δx² / λ and translate its odd-grid coordinates by
  half a sample. The independent [PSF routine](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/d36e8d20eb541b5d32341baba696fb295116b399/specula/lib/calc_psf.py)
  uses a half-bin input ramp on even grids and a 1/N² intensity factor.

Feeding the same relay samples to each Fraunhofer transform isolated the
focus error at ≤ 2.14 × 10⁻⁷ for Float32 and ≤ 1.42 × 10⁻¹³ for Float64.
All three CUDA nodes were captured. Reset reproduced every output, and
480² outputs matched `00a9fd36` bit for bit. The final 256-step runs
recorded zero host and device bytes. During a separate 480² Float64 run,
one step recorded 288 host bytes. Julia's allocation profiler traced the
allocation to a timer in CUDA.jl's `drain_retired_periodically`, where
`preserve_handle` rehashed a Julia table. No GC or timer was disabled.

### Sampling sensitivity

The [Gaussian probe](gaussian.csv) holds pitch, wavelength, propagation
distance (900 m) and 1/e amplitude radius (18 mm) fixed. The analytic field
is exp(−r² / (w²q)) / q with q = 1 + iλz / (πw²). The distance exceeds
N Δx² / λ on the 64² grid (720 m) and falls below it on 128² (1440 m).
On 64² the two reference libraries switch formulations. AOS retains
periodic propagation. Relative field errors were 2.22 × 10⁻⁹ for AOS,
1.15 × 10⁻¹³ for SPECULA and 5.18 × 10⁻² for unpadded HCIPy. Doubling
HCIPy's padding reduced its error to 1.19 × 10⁻¹³ with oversampling fixed
at one. HCIPy labels in the CSV give padding × oversampling. On 128²
all three methods with unit padding and oversampling were within 2 × 10⁻¹⁵.
This check applies to this smooth beam. Sampling and window convergence
still need to be checked for each physical scene.

### Reproducing the comparison

Use Julia 1.13.4, CUDA.jl 6.6.0 and the two linked Python checkouts with
their dependencies installed. The run used Python 3.13.5, NumPy 2.5.5
and SciPy 1.18.1. The sibling archive
`aos-fraunhofer-precision-20261211-tet4zIW8` retains the inputs, outputs,
allocation trace, environment and test logs.

```sh
dir=benchmarks/results/platform/2026-12-11-nested-optical-trains
out=$(mktemp -d)
julia --project=. --threads=1 "$dir/propagation.jl" cpu "$out"
julia --project=test/cuda --threads=1 "$dir/propagation.jl" cuda "$out"
PYTHONPATH=../hcipy:../SPECULA ITERAS_DISABLE_GPU=1 OPENBLAS_NUM_THREADS=1 \
    python3 "$dir/propagation.py" "$out"
```

## Earlier environment and reproduction

Julia 1.13.4, AMDGPU.jl 2.9.2, ROCm 7.2.1, Radeon 680M,
`HSA_OVERRIDE_GFX_VERSION=10.3.0`, one Julia thread and one BLAS thread.
The sibling archives `aos-nested-optical-trains-kOZTYRmp` and
`aos-optical-train-20261211-2BcuWa` retain the fixtures, allocation profiles,
CPU copy probes, and ROCprofiler CSV and database files. From the package
root, set `D` to the first archive.

```sh
bash "$D/run.sh" cpu cpu-allocation "$D/repeat.jl" cpu train 480
bash "$D/run.sh" amd amd-allocation "$D/repeat.jl" amd train 480
bash "$D/run.sh" amd streams "$D/streams.jl"
bash "$D/run.sh" cpu graph-cpu "$D/graph-check.jl" cpu
bash "$D/run.sh" amd wait-final-amd "$D/wait-final-amd.jl"
bash "$D/run.sh" cpu cpu-waits "$D/cpu-waits.jl"
bash "$D/run.sh" amd wait-alloc "$D/wait-alloc.jl"
bash "$D/run.sh" cpu wait-measure-cpu "$D/wait-measure.jl" cpu optical 480
bash "$D/run.sh" amd wait-measure-amd "$D/wait-measure.jl" amd optical 480
bash "$D/patched.sh" amd wait-patched "$D/wait-measure.jl" amd optical 480
bash "$D/wait-profile.sh" amd waits 480 trace
python3 "$D/wait-summary.py"
bash "$D/run.sh" amd forced-stock "$D/refresh.jl" amd
bash "$D/patched.sh" amd forced-patched "$D/refresh.jl" amd
bash "$D/profile.sh" amd train 480 trace
python3 "$D/summarize.py" "$D/amd-train-480-trace"
```
