# Fitted SPIDERS SCC spectral packing

The benchmark replays the application's generated `optics/generated/fitted/scc.yaml` with changing DM OPD, pupil OPD and pupil amplitude. It preserves the graph's 15 µm output sampling calibration, Float32 coherent-mode summation, eight wavelength channels, three anchors, 512 × 512 propagation grid and 221 × 221 intensity products. The graph publishes the fringed intensity. CUDA uses the existing selected-product propagation route, which packs 39 envelopes before synthesis. AMDGPU executes all three synthesis owners, which pack 39 unfringed, 39 fringed and three reference envelopes, respectively. [Compiled paths graph adapter](../../../../ext/compiled_paths_node.jl) · [Compiled paths executor](../../../../ext/compiled_paths.jl)

The benchmark changes how each executed synthesis packs its bound envelopes. One dispatch reads the device-resident table of array representations and writes the existing packed scratch. Field synthesis, coherent accumulation, optical propagation, interpolation, validation, and output publication use the existing operations. The candidate and baseline captures share the prepared owner, context, inputs, FFT plans and output storage. Each capture uses its own native graph executable. The table retains the binding order and is held alive through all replays. [Benchmark](fitted_spectral.jl) · [Spectral synthesis kernels](../../../../src/optics/spectral_synthesis.jl)

## Measured results

| Backend | Native nodes baseline → table | p50 ms baseline → table | p90 ms baseline → table | Maximum ms baseline → table | Median paired change | Paired change interquartile range |
|---|---:|---:|---:|---:|---:|---:|
| CUDA | 1,612 → 1,574 | 10.268 → 10.223 | 10.341 → 10.277 | 11.083 → 10.982 | −0.51% | −0.73% to −0.30% |
| AMDGPU | 5,609 → 5,531 | 729.933 → 740.085 | 1,008.354 → 1,007.051 | 2,178.855 → 2,267.092 | −0.08% | −1.97% to +2.01% |

The CUDA candidate saved a paired median of 53 µs per completed frame. Across three repetitions, the median paired reduction ranged from 0.41% to 0.57%. Its 39 descriptors occupied 1,560 bytes of device storage.

The AMDGPU median paired change varied across repetitions, at −0.46%, +0.01%, and +0.33%. The baseline p50 rose from 480 ms to 756 ms and 827 ms across those repetitions. The 78 saved dispatches produced no repeatable whole-frame improvement under these conditions. The 81 descriptors occupied 2,592 bytes of device storage.

Each backend passed 34 checks and contributed 123 raw pairs. The paired change is `100 × (table time / baseline time − 1)` for each pair. Absolute times are pooled within each backend. [Raw timings](fitted_spectral.csv)

## Measurement boundary

Each timed frame stages the three already resident input arrays through `copyto_graph_input!`, then executes `step_graph!` through graph completion and input-status validation. Three repetitions alternate baseline-first and table-first across 41 paired, single-frame samples. Both members of a pair use the same input. Across pairs, four deterministic, distinct input frames repeat. Each repetition resets both graph states and warms each on all four frames before measurement. The interval excludes upload of the input fixtures, preparation, capture, and image readback. The timing describes synchronous completion of the fitted optical graph on a shared workstation. Other Julia jobs were active, with possible device contention during AMDGPU timing. The instrument service, detector electronics, transport and RTC are outside this boundary.

Before timing, the harness compares byte digests of the published image, all computed intensity outputs and packed envelopes after four changing input frames. It poisons the outputs and packed scratch before candidate replay, checks that the observed image changes across input states, exercises invalid pupil OPD, checks that the failed frame leaves the step sequence unchanged, and verifies reset and exact first-frame replay.

## Reproduction

The fitted optical files came from the sibling `adaptive-optics-simulations` checkout at `321af0d`. The application root supplied to the harness was `../adaptive-optics-simulations/spiders`. The graph SHA-256 is `193e6a840a95072a1e7fcabc878da199f848698ddedd3508aae62c59f843c3ab`, the fitted `sky.yaml` model digest is `18a3e6c2c658bb23e5f83434c816c8f06784e7c1c83fa318998559760f88b969`, and the reference-amplitude FITS digest is `c3afd248765caff2dea8c91839a2cd801a172e1a9fe0f87cabe51fc2fa715394`. The harness verifies the declared model and reference hashes.

The CUDA environment uses Proper.jl `7511642` (0.4.4), CUDA.jl 6.6.0 and KernelAbstractions 0.10.9. The GPU was a GeForce RTX 3080 with driver 620.70.06. The AMDGPU environment uses the registered Proper.jl 0.4.4, AMDGPU.jl 2.9.2 and KernelAbstractions 0.10.1. Its GPU was the integrated Radeon 680M with ROCm 7.2.1. The original local manifests have SHA-256 `a76191b4761b3fce77cec8e221e4acd11b3e17d4ea729e9d454dbf3c52c22254` for CUDA and `500c2480ef14c047af4c3a03a61036f8251c4024b24e2e7394d6c4cf24593899` for AMDGPU. Both runs use AdaptiveOpticsSim source equivalent to `2efc5406`, Julia 1.13.4 on a Ryzen 7 6800H and Linux 6.12.117+deb13-amd64. Julia, BLAS and FFT-provider thread counts are each one. [CUDA environment](fitted-cuda-environment.tar.gz) · [AMDGPU environment](fitted-amdgpu-environment.tar.gz)

Run from the AdaptiveOpticsSim checkout root. Extract each environment under `test/` so the checkout-relative package paths resolve. The CUDA environment expects a sibling `Proper.jl` checkout at `7511642`. The fitted optical files must already be available at `app`.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
review=benchmarks/results/platform/2026-12-09-sh-mosaic-fitted-spectral
bench="$review/fitted_spectral.jl"
app=../adaptive-optics-simulations/spiders
cuda_env=$(mktemp -d "$PWD/test/fitted-cuda-XXXXXXXX")
amd_env=$(mktemp -d "$PWD/test/fitted-amdgpu-XXXXXXXX")
tar -xzf "$review/fitted-cuda-environment.tar.gz" -C "$cuda_env"
tar -xzf "$review/fitted-amdgpu-environment.tar.gz" -C "$amd_env"
julia --startup-file=no --project="$cuda_env" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="$amd_env" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no -O2 --project="$cuda_env" "$bench" cuda "$app" scc fitted-cuda.csv 41 3
HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm \
  julia --startup-file=no -O2 --project="$amd_env" "$bench" amdgpu "$app" scc fitted-amdgpu.csv 41 3
```
