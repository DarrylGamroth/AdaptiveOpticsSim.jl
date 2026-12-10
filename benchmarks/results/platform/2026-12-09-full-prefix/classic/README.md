# REVOLT Classic native frame control

The [Classic GPU follow-up](../../2026-12-09-classic/README.md) measures the same graph before and after runtime optimizations and adds a scalar CPU check of the moving atmosphere to the replay driver. The results below predate that check.

The authored Classic production graph at simulation revision `321af0da7231597ce1a279a67e7607f76213a5e4` composes the moving atmosphere and HSDM277 mirror OPD, feeds a single native Shack–Hartmann photon-rate node, and ends at one CMOS detector. The exposed OPD and rate outputs are observations along this route. No Proper propagation or optical fork exists in this graph. The complete native frame is a control for the shared-prefix campaign.

The replay reads the production settings from `revolt-classic/simulation/configuration.yaml`, including the 480 × 480 pupil. It uses the grid Gaussian HSDM277 with 277 commands, the authored 2 ms model cadence and 1.896 ms exposure, the 352 × 352 detector, and the production atmospheric and CMOS noise settings. It uses the prior benchmark's alternating ±10 nm OPD input on actuator one, following the declared zero command for the first frame.

## Measurement

One synchronous timed frame starts immediately before stepping the prepared graph at its next model timestamp. It includes completion, staging the camera image to the host, and validating and adopting the command for the following frame. It ends when command adoption completes. The CPU uses streamed execution. Each GPU uses a native capture of all five nodes. The harness bypasses PipeWire transport, wire encoding, the RTC, pacing and optional optical diagnostics. One frame is in flight at a time. The resulting distribution measures service time under that load.

A separate warmed block measures Julia GC-accounted allocation bytes and counts. On each GPU, it also takes the difference of the backend's device allocation bytes and counts over the same block. These counters cover allocations accounted for by the backend package. Opaque driver and library reservations and total device residency are outside their scope. Timing samples, per-trial medians and other percentiles, and allocation totals are retained in the raw replay archive.

## Science checks

The production graph runs unchanged, including stochastic atmosphere and CMOS noise. After timing, the driver captures the realized production atmosphere OPD and current mirror response over 12 sequential frames. The authored calibration graph runs the CPU oracle with that same atmosphere OPD as its uncompensated input and the same preceding command. This qualifies the downstream mirror, pupil, Shack–Hartmann optics and photon rate at matched inputs. Checks on the atmospheric OPD cover finite values and evolution on each backend.

For each frame, the driver compares pupil and mirror OPD, the actual 120 × 120 × 256 complex focal FFT stack retained by the lenslets, and the 352 × 352 cell-integrated photon-rate image. It records relative ℓ₂ errors and the relative difference of total detector-plane photon rate. A second, untimed run of the authored calibration graph on each accelerator checks the noiseless integer detector image against the CPU calibration graph.

The production CMOS images are stochastic. A CPU instance of the authored production detector consumes the same realized photon-rate maps as the target detector. The driver checks the target ADC range and compares residual mean and variance after subtracting the expected signal in ADU, as well as the zero fraction. The dark and illuminated groups are pooled separately over the 12 frames. This comparison tests gross detector statistics under backend-specific RNG streams.

## Results

The Ryzen 7 6800H host used Julia 1.13.4 and logical CPU 10. The NVIDIA GeForce RTX 3080 used CUDA.jl 6.6.0 with CUDA 13.5. The integrated AMD Radeon used AMDGPU.jl 2.9.2 with the `gfx1030` runtime override for the physical `gfx1035` device. The three measurements ran serially.

| Execution | Timed frames | p50 (ms) | p95 (ms) | p99 (ms) | Maximum (ms) | Range of trial medians (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU stream | 192 | 32.343 | 33.469 | — | 35.798 | 31.825–32.693 |
| CUDA capture | 2,048 | 0.664 | 0.687 | 0.695 | 0.756 | 0.664–0.666 |
| AMDGPU capture | 2,048 | 7.223 | 7.370 | 7.509 | 10.248 | 7.213–7.240 |

All three allocation blocks recorded 0 Julia bytes and 0 Julia allocations over 64 CPU frames or 512 GPU frames. Each GPU recorded 0 device bytes and 0 device allocations over its measured block.

| Execution | Peak complex field relative ℓ₂ | Peak photon-rate image relative ℓ₂ | Peak flux relative error | Peak noiseless camera difference |
| --- | ---: | ---: | ---: | --- |
| CPU stream | 0 | 0 | 0 | Identical |
| CUDA capture | 1.835 × 10⁻⁷ | 1.007 × 10⁻⁷ | 2.453 × 10⁻⁸ | 1 ADU at one pixel |
| AMDGPU capture | 1.653 × 10⁻⁷ | 1.114 × 10⁻⁷ | 2.622 × 10⁻⁸ | Identical |

The matched mirror and pupil OPD were identical on all 12 frames for each target. The GPU detector residual means agreed with their matched-rate CPU references within 0.007 ADU, variances within 0.014 ADU², and zero fractions within 0.00151. The camera check pooled 255,552 dark and 1,231,296 illuminated pixel samples per target.

The raw archive is `../archives/aos-full-prefix-20261209/classic/`. The accepted runs are `cpu/`, `cuda-final/` and `amdgpu/`, each with per-frame `samples.csv`, a `result.toml` receipt and an adjacent console log.

## Reproduction

The driver is [replay.jl](replay.jl). From the repository root, run with one Julia thread pinned to logical CPU 10 and a fresh output directory. Select the same candidate environments as the measurement.

```sh
instrument_env=$(realpath ../archives/aos-spiders-waits-20261209/instrument-env)
candidate=$(realpath ../archives/aos-spiders-waits-20261209)
classic_source=$(realpath ../adaptive-optics-simulations/revolt-classic)
replay=benchmarks/results/platform/2026-12-09-full-prefix/classic/replay.jl
export JULIA_LOAD_PATH="@:$instrument_env:@stdlib"
export OPENBLAS_NUM_THREADS=1

taskset -c 10 julia --startup-file=no --threads=1 --project="$candidate/candidate-cpu-env" \
  "$replay" cpu "$classic_source" classic-cpu 32 64 3
taskset -c 10 julia --startup-file=no --threads=1 --project="$candidate/candidate-cuda-env" \
  "$replay" cuda "$classic_source" classic-cuda 64 512 4
HSA_OVERRIDE_GFX_VERSION=10.3.0 LD_LIBRARY_PATH=/opt/rocm/lib \
  taskset -c 10 julia --startup-file=no --threads=1 --project="$candidate/candidate-amd-env" \
  "$replay" amdgpu "$classic_source" classic-amdgpu 64 512 4
```
