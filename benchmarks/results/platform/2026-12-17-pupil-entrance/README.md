# Centered pupil phase in the CAL2 and SPIDERS camera graphs

An earlier experiment compared
two ways to form an entrance field without retaining padded maps. This test
keeps both maps, including the OPD scratch used by the live mirror. The
aperture, masking, propagation joins, FFT layout and pixel integration are
unchanged.

## Physical and storage contract

On a centered, unresampled p × p pupil inside an even n × n wavefront,
the field is A exp(i 2π OPD / λ) on the input square and zero everywhere
else. For each one-based coordinate i, the kernel writes the retained
sample at i + floor(n/2) − floor(p/2) and the corresponding complex
field at mod1(i − floor(p/2), n). It uses Proper's phase operation and the
prepared propagation's original coefficient precision. The entrance
geometry is the same snapshot used to prepare the first optical surface.

The field is cleared each time. Preparation and reset zero both retained
borders. A live OPD screen reuses the padded OPD plane and can dirty its
border, so those trains clear the OPD again before writing the pupil.
The amplitude border has no other writer. A supplied pupil grid can
illuminate cells outside this square and uses the ordinary interpolation
path. Full-grid execution remains available for dense pupils.

| Optical train | Pupil → field | Phase samples before → after | Reduction |
| --- | --- | ---: | ---: |
| SPIDERS LLOWFS | 102² → 1024² | 1,048,576 → 10,404 | 99.01% |
| CAL2 SCC, either branch | 240² → 3072² | 9,437,184 → 57,600 | 99.39% |
| CAL2 LLOWFS | 240² → 4096² | 16,777,216 → 57,600 | 99.66% |

For Float32 the previous GPU kernel wrote 16n² bytes to the field and
the two maps. The new path writes 8n² + 16p² bytes plus 4n² when clearing
OPD after live screens. This model counts logical stores, excluding
input reads, cache effects, memory transactions and FFT traffic. Retained
storage capacity is unchanged. The benefit trades one full-grid phase
kernel for a field clear, an optional OPD clear and a small pupil kernel.

## Method

The base is local main `fbd423ee9688ab631c499532679b86e7842edbfa`.
The candidate is the pupil change in this checkout. Pre-existing
REVIEW.md edits, the untracked FFT experiment and the preceding
propagation experiment were left alone. Instrument checkout
`63de4419a92e09246ae6fc34b3be38e4d4f11139` had unrelated edits.
The selected CAL2 and SPIDERS camera YAML and generated optics were
unchanged. Proper.jl was at `9df4ed4b596f5a2ee1cf9bae1c08659dec848094`.

[The driver](replay.jl) calls the RTC configuration loader on the actual
camera branches with the configured settings. It uses the supplied SPIDERS
pupil and a circular CAL2 entrance at unit amplitude. It stages a flat
wavefront and 400 nm × (u − 0.4v) in normalized pupil coordinates. Readback,
digests, input staging and checks are outside the timed region. These are
individual camera steps through rectangular pixel integration. They exclude
detector electronics, inter-camera coordination and the complete RTC loop.

The unmodified source was loaded from a Git archive in separate Julia
processes. For each illumination the driver saves the field digest and
detector image per backend, plus the CPU complex field. The updated
process checks those references before timing. During the paired trial
the driver reconstructs a second owner with full-grid execution selected.
The two graphs use the same live inputs, FFT plans, buffers and completion
context and have separate step counters. Only one graph runs at a time.
The control is captured independently on each GPU. The CPU runs ordinary
stream graphs. Both paths run through step_graph! with completion included.
The isolated entrance uses its own capture and the same prepared phase.

Each series has four blocks with alternating order, after warmup. Per
block the SPIDERS graph runs four times on CPU and 16 times per GPU.
Each CAL2 branch runs once on CPU and Radeon, five times on CUDA.
Isolated entrances run four times on CPU and 32 times per GPU. CSV
timings are nanoseconds per call with allocation totals per block.
Other jobs were active on the host. The before series is the independent
numerical reference. Timing comparisons use control_graph against graph
and control_entrance against entrance in the after files to reduce drift.

## Results

Times are medians of four block medians, full grid → pupil only. Wins
count paired blocks with lower median time. The p95 uses the nearest
rank across calls. For CPU and Radeon CAL2 this is the maximum of just
four observations per variant.

| Backend | Camera | Entrance ms | Change | Wins | Camera ms | Change | Wins | Camera p95 ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU | SPIDERS LLOWFS | 7.125 → 1.045 | -85.3% | 4/4 | 226.220 → 212.462 | -6.1% | 3/4 | 243.330 → 248.391 |
| CPU | CAL2 SCC | 70.853 → 6.955 | -90.2% | 4/4 | 11087.885 → 10957.901 | -1.2% | 2/4 | 11889.358 → 11089.599 |
| CPU | CAL2 LLOWFS | 137.973 → 12.528 | -90.9% | 4/4 | 14600.694 → 14630.768 | +0.2% | 2/4 | 15074.430 → 16295.395 |
| CPU | CAL2 unfringed SCC | 65.883 → 6.581 | -90.0% | 4/4 | 10602.460 → 10495.368 | -1.0% | 4/4 | 10670.162 → 10624.814 |
| CUDA | SPIDERS LLOWFS | 0.0388 → 0.0292 | -24.6% | 4/4 | 1.736 → 1.726 | -0.5% | 4/4 | 1.757 → 1.744 |
| CUDA | CAL2 SCC | 1.601 → 0.1309 | -91.8% | 4/4 | 58.038 → 56.770 | -2.2% | 4/4 | 58.081 → 57.965 |
| CUDA | CAL2 LLOWFS | 2.657 → 0.2120 | -92.0% | 4/4 | 88.257 → 86.004 | -2.6% | 4/4 | 88.491 → 86.270 |
| CUDA | CAL2 unfringed SCC | 1.601 → 0.1311 | -91.8% | 4/4 | 58.023 → 56.772 | -2.2% | 3/4 | 58.082 → 58.599 |
| AMDGPU | SPIDERS LLOWFS | 1.040 → 0.2828 | -72.8% | 4/4 | 32.542 → 32.470 | -0.2% | 2/4 | 33.912 → 33.412 |
| AMDGPU | CAL2 SCC | 8.391 → 1.297 | -84.5% | 4/4 | 847.579 → 844.721 | -0.3% | 4/4 | 849.096 → 845.422 |
| AMDGPU | CAL2 LLOWFS | 14.891 → 2.628 | -82.4% | 4/4 | 1284.765 → 1281.733 | -0.2% | 3/4 | 1293.885 → 1297.690 |
| AMDGPU | CAL2 unfringed SCC | 8.375 → 1.508 | -82.0% | 4/4 | 866.371 → 851.450 | -1.7% | 3/4 | 897.969 → 866.799 |

The entrance improved in all 48 pairs. The largest consistent camera
gain was CUDA CAL2 LLOWFS at 2.6%. CPU CAL2 LLOWFS split its four pairs
and the median increased 0.2%. Treat small whole-camera changes as
inconclusive, especially on CPU and Radeon. The entrance is a small
fraction of the overall computation.

## Parity and execution

All 24 combinations of backend, camera and illumination matched the
unmodified revision on the same device. SHA-256 matched on the complex
output bytes and detector images passed Julia's isequal. Across GPUs
the largest [errors against CPU](parity.csv) were 7.23 × 10⁻⁶ in relative
field norm, 1.07 × 10⁻⁵ in relative image norm and 1.01 × 10⁻⁵ in relative
total flux, rounded up. Reset cleared both maps and the detector and
reproduced the original flat image.

CUDA and AMDGPU each captured both camera nodes in one graph. The
isolated entrance capture grew from one native node to two for CAL2
and three for SPIDERS, including its live OPD clear. All warmed isolated
candidate entrances, including the size sweep, had zero host and device
allocations. Across 28 CPU, 124 CUDA and 76 Radeon timed candidate
camera steps, CPU and CUDA had zero host allocations and neither GPU
reported a device allocation. The Radeon CAL2 LLOWFS step in block 2
allocated 128 host bytes during an AMDGPU statistics refresh. The paired
SCC control and two independent baseline blocks also recorded 128 bytes
during refreshes. See the [forced refresh control](../2026-12-17-lazy-optics/README.md#amdgpu-refresh-control).
Eager GC remained enabled. Unconditional zero host allocation on AMDGPU
is unverified.

## Selection by grid size

[The sweep](sweep.jl) directly compares both methods for a tilted
Float32 input without live OPD screens and checks equal complex fields.
Each block has four CPU or 64 GPU calls per variant. Sizes give the
wavefront width followed by the pupil width.

| Backend | n × p | Entrance ms | Change | Wins |
| --- | --- | ---: | ---: | ---: |
| CPU | 128x16 | 0.0716 → 0.0042 | -94.1% | 4/4 |
| CPU | 128x64 | 0.0891 → 0.0504 | -43.5% | 4/4 |
| CPU | 256x32 | 0.2883 → 0.0176 | -93.9% | 4/4 |
| CPU | 256x128 | 0.3714 → 0.2169 | -41.6% | 4/4 |
| CPU | 512x64 | 1.275 → 0.0780 | -93.9% | 4/4 |
| CPU | 512x256 | 1.485 → 0.8375 | -43.6% | 4/4 |
| CPU | 1024x128 | 7.010 → 1.000 | -85.7% | 4/4 |
| CPU | 1024x512 | 8.360 → 4.141 | -50.5% | 4/4 |
| CUDA | 128x16 | 0.0109 → 0.0118 | +9.0% | 0/4 |
| CUDA | 128x64 | 0.0108 → 0.0119 | +10.0% | 0/4 |
| CUDA | 256x32 | 0.0195 → 0.0121 | -38.0% | 4/4 |
| CUDA | 256x128 | 0.0195 → 0.0120 | -38.6% | 4/4 |
| CUDA | 512x64 | 0.0547 → 0.0130 | -76.1% | 4/4 |
| CUDA | 512x256 | 0.0546 → 0.0220 | -59.8% | 4/4 |
| CUDA | 1024x128 | 0.0408 → 0.0228 | -44.0% | 4/4 |
| CUDA | 1024x512 | 0.0430 → 0.0311 | -27.8% | 4/4 |
| AMDGPU | 128x16 | 0.0345 → 0.0171 | -50.4% | 3/4 |
| AMDGPU | 128x64 | 0.0320 → 0.0219 | -31.7% | 4/4 |
| AMDGPU | 256x32 | 0.0751 → 0.0253 | -66.3% | 4/4 |
| AMDGPU | 256x128 | 0.0814 → 0.0460 | -43.5% | 4/4 |
| AMDGPU | 512x64 | 0.2659 → 0.0672 | -74.7% | 4/4 |
| AMDGPU | 512x256 | 0.2594 → 0.1250 | -51.8% | 4/4 |
| AMDGPU | 1024x128 | 0.9615 → 0.2053 | -78.6% | 4/4 |
| AMDGPU | 1024x512 | 0.6815 → 0.3562 | -47.7% | 4/4 |

Preparation selects the pupil kernel for centered pupils with p ≤ n/2
on CPU and additionally requires n ≥ 1024 on GPU. The separate clear
cost 9–10% on CUDA at 128². Both GPUs improved at 256² and 512² in
isolation. The conservative GPU threshold is the smallest grid checked
in paired camera replays with a live OPD screen. Further tuning should
include a small camera with that additional clear.

## Reproduction

Julia 1.13.5, FFTW.jl 1.10.0, Proper.jl 0.4.7, PipeWireAORTC 0.9.1
and AdaptiveOpticsSimPipeWireHIL 0.6.1 on a Ryzen 7 6800H. The project
requires Julia 1.13, excluding the Julia 1.10 LTS line. CUDA.jl 6.6.0
ran on the RTX 3080. AMDGPU.jl 2.13.1 used local ROCm 7.2.1 on the Radeon
680M. Use the [camera environments](../2026-12-17-pixel-integration/README.md#reproduction)
with SHA available. The four project variables below point to environments
using the reference or current AOS checkout and the respective GPU package.
The CPU uses the CUDA environment without importing CUDA.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
here=benchmarks/results/platform/2026-12-17-pupil-entrance
export CAMERA_BENCH="$here"
work=$(mktemp -d)
sim=$(realpath ../adaptive-optics-simulations)
for revision in before after; do
    for device in cpu cu amd; do
        if [ "$revision" = before ]; then
            project="$base_app"
            if [ "$device" = amd ]; then project="$base_amd"; fi
        else
            project="$app"
            if [ "$device" = amd ]; then project="$amd_app"; fi
        fi
        julia --startup-file=no --compiled-modules=existing --project="$project" \
            -e 'include(joinpath(ENV["CAMERA_BENCH"], "replay.jl"))
                ARGS[2] == "after" && include(joinpath(ENV["CAMERA_BENCH"], "sweep.jl"))' \
            "$device" "$revision" "$sim" "$work"
    done
done
```

## Focused regressions

The prepared train tests cover Float32 and Float64, odd and even
pupils, a sampled grid that illuminates points beyond the centered
square, poisoned field storage, changing live inputs, OPD scratch after
a mirror, captured replay on both GPUs and reset.

- CPU passed 380 checks in `test/proper/prepared_train.jl` via
  `check_prepared_train(Array, AdaptiveOpticsSim.Backends.HostComputeDevice())`.
  The additional `test/test_proper_optical_train.jl`, `test/proper/runtime_opd.jl`,
  `test/proper/shared_prefix.jl` and `test/proper/camera_graph.jl`
  selectors passed 773 checks.
- GPU runs used `check_prepared_train(storage, target; captured=true)`
  with the device array constructor and corresponding compute device.
  Including `test/cuda_proper_runtime_opd.jl` on CUDA and
  `test/amdgpu_proper_runtime_opd.jl` on Radeon brought the totals to
  758 and 431 checks respectively.
