# Static masks in the SPIDERS optical train

The baseline is AdaptiveOpticsSim `b226f46a6dddd01939ae729afe5a519da7fa81d1`. The candidate shifts fixed masks into FFT order during train preparation and applies them directly to the live field. By source accounting, each matched frame drops two mask shifts in the shared prefix for the apodizer and focal-plane mask, and three more for the Lyot stops in the branch continuations. The seven distinct optical train workspaces each drop a 1024 × 1024 `ComplexF32` shift plane, for 56 MiB of logical scratch. The allocation probes measure steady-state allocations during frame submission. The replay uses the ordinary 20-step prefix in both configurations and confirms four captured coordinated nodes per process. CUDA also prepares the independent paths in each configuration. AMDGPU runs those paths through the ordinary train.

The monochromatic 1024 × 1024 instrument and deterministic pupil and DM inputs are pinned at simulations revision `321af0da7231597ce1a279a67e7607f76213a5e4`. The replay compares three complex fields at the shared fork and two fields from the independent fallback with independently stepped CPU trains. It also compares 11 optical and eight noiseless detector images with their CPU references. Limits are 10⁻⁴ relative L2 and 2 × 10⁻⁵ relative field energy or image flux. Each process warms the same input for 128 submissions, times one full submission at a time through both camera callbacks, and then measures 32 separate warmed host and device allocation probes. The model timestamp advances in 10 ms steps and the active SCC phase alternates each frame. Each timing ends when both camera callbacks have completed. [Replay](../2026-12-09-full-prefix/spiders/replay.jl)

## Results

| GPU | Timed frames per variant | Median before → after | Median change | p95 before → after | p99 before → after |
| --- | ---: | ---: | ---: | ---: | ---: |
| GeForce RTX 3080 | 1,200 | 4.661 → 4.496 ms | −3.53% | 4.723 → 4.533 ms | 4.800 → 4.568 ms |
| Radeon 680M | 256 | 76.182 → 73.661 ms | −3.31% | 84.618 → 80.550 ms | 100.608 → 80.841 ms |

Each GPU ran two pairs of fresh processes, one in baseline-first order and one in candidate-first order. The RTX median fell by 3.74% in the first pair and 3.40% in the second. The Radeon median fell by 5.10% and 5.20%, respectively. Concurrent CPU tests on logical CPU 10 overlapped portions of the first baseline processes on the shared host. Both candidate-first pairs ran after those tests finished. The first Radeon baseline had a p99 of 103.312 ms, and the reverse-order baseline had a p99 of 80.729 ms. The pooled table uses sample medians and nearest-rank tail percentiles. [Per-process results in launch order](runs.csv) · [Pooled results](pooled.csv)

All ten sampled candidate fields were byte-identical to the same-device baseline fields in the first pairs. All five field comparisons and 19 image comparisons with CPU references produced identical error values across the four processes on each GPU. All 256 device allocation probes and 255 of 256 host allocation probes reported zero allocations. One frame in the first Radeon baseline recorded seven host allocations totaling 112 bytes. [Field comparisons](field-deltas.csv) · [CPU comparisons and allocation counts](runs.csv)

The focused CPU selectors checked the complex field of an asymmetric mask against an independent interpolation formula in Float32 and Float64, off-axis circular transmission and reflection, and polychromatic, prepared and ordinary propagation. The GPU selectors exercised streamed and captured execution against CPU, changing OPD inputs, reset, and preservation of shared mask coefficients. All passed. The selector commands and logs are in the local archive. [CPU mask checks](../../../../test/proper/sampled_masks.jl) · [CUDA capture](../../../../test/cuda_proper_optical_train.jl) · [AMDGPU capture](../../../../test/amdgpu_proper_capture.jl) · [AMDGPU shared masks and reset](../../../../test/amdgpu_shared_prefix_alias.jl)

## Platform and reproduction

The AMD Ryzen 7 6800H host ran Debian 13.7 and Linux 6.12.117 with Julia 1.13.4, PipeWireAORTC 0.7.44, and Proper 0.4.4. CUDA 6.6.0 and KernelAbstractions 0.10.9 used logical CPU 4, a GeForce RTX 3080, driver 620.70.06, and a local Proper checkout at `751164245c157f74d0d8170c16d549e05acc62d4`. AMDGPU 2.9.2 and KernelAbstractions 0.10.1 used logical CPU 6, a Radeon 680M, ROCm 7.2.1 with `HSA_OVERRIDE_GFX_VERSION=10.3.0`, and Proper registry tree `2a3a14e6946b7843df111b1ce94a1c208a080f47`. Both cores used the `powersave` governor. Replay processes used one Julia, BLAS, and FFT provider thread.

The local archive at `../archives/aos-static-masks-20261209` contains the source diffs, environment locks, exact launch commands and timestamps in each run's `order.log`, raw timings, allocation counters, CPU comparisons, and saved complex fields. The primary and instrument environments both pin the selected AdaptiveOpticsSim checkout. The baseline uses a detached checkout and the candidate uses the main checkout. Both reuse the SPIDERS dependency locks from the [full-prefix study](../2026-12-09-full-prefix/spiders/README.md).

From the candidate checkout, set `archive` to the archive's absolute path and select a fresh run label. The runner sets `AOS_PREFIX_VARIANT=baseline` for either source checkout.

```bash
study="$PWD/benchmarks/results/platform/2026-12-09-full-prefix/spiders"
archive=$(realpath ../archives/aos-static-masks-20261209)
git worktree add --detach "$archive/baseline" b226f46a
git -C ../adaptive-optics-simulations worktree add --detach "$archive/simulations" 321af0da
AOS_SAVE_FIELDS=1 bash "$archive/run.sh" "$study" "$archive" \
  "$archive/baseline-instrument-env" cuda baseline cuda-replay-baseline timing 600
AOS_SAVE_FIELDS=1 bash "$archive/run.sh" "$study" "$archive" \
  "$archive/candidate-instrument-env" cuda candidate cuda-replay-candidate timing 600
```

Use `amdgpu` and 128 timed frames for the Radeon. To reproduce the sequence, run two pairs per device, with the baseline first in one pair and the candidate first in the other.
