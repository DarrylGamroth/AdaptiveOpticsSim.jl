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
The ordinary and captured CUDA paths agreed exactly. The production
coefficient formula and comparison tolerances are unchanged.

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
