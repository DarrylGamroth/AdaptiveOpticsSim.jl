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

## Graph composition check

A CPU prototype used the existing graph-node interface to run a common
two-drift relay once and publish its complex output to two different focal
branches. Both branches bound the same intermediate array. Their outputs
matched separate propagation calls exactly, reset and replay reproduced the
science image, and a warmed graph step allocated zero Julia heap bytes.
This prototype exercised ordinary CPU graph execution. The separate AMDGPU
capture and reset checks exercised the existing layered atmospheric node.

## Environment and reproduction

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
bash "$D/run.sh" cpu graph "$D/graph-prototype.jl"
bash "$D/run.sh" amd forced-stock "$D/refresh.jl" amd
bash "$D/patched.sh" amd forced-patched "$D/refresh.jl" amd
bash "$D/profile.sh" amd train 480 trace
python3 "$D/summarize.py" "$D/amd-train-480-trace"
```
