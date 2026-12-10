# GPI2 pyramid sensor and EMCCD replay

GPI2 supplies the workload. The changes apply to the shared pyramid wavefront sensor and clipped-Gaussian EMCCD register. No production code selects a graph or instrument by name.

The graphs use a 240² pupil, a 960² grid with 24 modulation points, and a 240² detector. The published camera image adds two zero rows. `production` uses an analytic pupil. The configured `optical-reference` adds a 480² science relay. `pwfs-dm-planes` uses the propagated complex field for the sensor.

## Device work per completed frame

| Graph | RTX 3080 kernels | CUDA clears | Radeon 680M dispatches |
| --- | ---: | ---: | ---: |
| production | 37 → 36 | 1 → 0 | 42 → 38 |
| optical-reference | 167 → 166 | 2 → 1 | 229 → 225 |
| pwfs-dm-planes | 148 → 147 | 1 → 0 | 189 → 185 |

[Frames 17–20](trace-counts.csv) had the same counts in each case. Nsight Systems counts native CUDA memsets separately. ROCprofiler counts ROCclr fills as dispatches. Neither profiler recorded a memory transfer in the step. Device kernels still write distinct graph products. Command staging and camera readback were outside these measurements.

- Both pupil inputs now share the modulation loop, FFT, mask and intensity integration. Each tilt gets an amplitude weight before propagation. The first batch writes the intensity directly, removing a 3,686,400-byte clear. Later batches accumulate in the original order.
- The enqueued EM register evaluates the existing counter-based normal sample in the multiplication kernel. The draw sequence still advances once. This removes one kernel and the write and read of the noise plane for that stage.
- On AMDGPU, a square ComplexF32 stack uses the existing pair of transposes when both native 2-D plans require at least one stack each and both axis plans require zero work bytes. Preparation queries rocFFT before allocating the selected storage. A resized workspace retains its existing layout. This preparation step uses AMDGPU.jl’s internal rocFFT plan query. The paired path keeps the spectrum transposed through the mask and the first inverse transform. This removes two of the four transpose dispatches.

On the Radeon, the native forward and inverse work areas for 960² × 24 totaled 377,486,336 bytes. The paired layout used a single 176,947,200-byte stack and zero axis work bytes. These figures exclude the common field stack and private driver storage. The 240² × 4 and 512² × 24 cases kept native plans with zero work bytes. The 480² × 16 case selected the paired path.

## Warmed frame time

Each [run](runs.csv) used one Julia process, one frame in flight and a fixed nonzero mirror command. A fresh graph with 10 m/s wind ran 32 warmups, 128 timed synchronous `step_graph!` calls, two allocation warmups and 128 separate allocation probes. Timing includes completion and publication on the device. It excludes setup, profiling, host I/O and command changes. The table compares the first complete unprofiled runs on a shared host.

| Graph | RTX 3080 median (ms) | Radeon 680M median (ms) | Radeon reduction |
| --- | ---: | ---: | ---: |
| production | 3.376 → 3.359 | 61.481 → 48.932 | 20.4% |
| optical-reference | 4.177 → 4.168 | 73.775 → 58.592 | 20.6% |
| pwfs-dm-planes | 4.100 → 4.093 | 73.958 → 54.539 | 26.3% |

CUDA median changes were below 0.6%. Its optical-reference p95 rose from 4.212 to 4.393 ms. There is no clear CUDA latency improvement. All CUDA probes showed zero Julia allocations. Two of 384 revised AMDGPU probes recorded seven Julia allocations totaling 112 bytes each, compared with three such probes before. This pattern is consistent with the [AMDGPU pool refresh previously profiled](../2026-12-09-detector-poisson/README.md). All device allocation counters were zero. They measure package allocator activity and exclude private driver reservations.

A separate Radeon replay reported a HIP illegal address during input upload while preparing the second graph. Another process was profiling that GPU concurrently. That incomplete run is excluded. The cause is unresolved. Both isolated runs completed all three graphs. The second reproduced all saved optical and detector arrays byte for byte, with median times of 49.218, 57.571 and 55.549 ms in table order. Its 384 allocation probes recorded 224 Julia bytes across 2 frames and zero device allocations.

## Numerical checks

[Optical parity](parity.csv) uses three mirror commands (flat, positive, negative), zero wind and the same CPU phase screen on each backend. The CPU comparison uses the revised CPU implementation. The baseline comparison uses the previous implementation on the same backend. The checks cover atmosphere and composed pupil OPD, photon rate, the complex fields at the relay and sensor, the science image, and the exact orientation of the pupil crop. The science field comes from the final Proper workspace during validation only.

Relative errors use the reference ℓ₂ norm or peak absolute value as the denominator. Flux is the sum of the image or the sum of squared complex magnitudes. OPD has no flux metric. The limits against CPU are 5 × 10⁻⁴ for ℓ₂ and peak error and 5 × 10⁻⁵ for flux. The corresponding limits against each backend's baseline are 10⁻⁴ and 2 × 10⁻⁵.

| Worst relative error against CPU | RTX 3080 | Radeon 680M |
| --- | ---: | ---: |
| Pupil OPD, ℓ₂ | 0 | 0 |
| Complex field, ℓ₂ | 2.74 × 10⁻⁶ | 2.29 × 10⁻⁶ |
| Photon-rate image, ℓ₂ | 1.30 × 10⁻⁶ | 9.43 × 10⁻⁷ |
| Integrated photon rate | 1.08 × 10⁻⁶ | 8.40 × 10⁻⁷ |
| Science image, ℓ₂ | 3.00 × 10⁻⁶ | 2.30 × 10⁻⁶ |
| Science image total flux | 1.64 × 10⁻⁶ | 1.18 × 10⁻⁶ |

The CUDA products matched their baseline exactly. The relative ℓ₂ change to the Radeon photon-rate image stayed below 6.25 × 10⁻⁸. The CPU photon-rate image changed by at most 7.86 × 10⁻⁸ in relative ℓ₂. The [detector signals and camera frames](seeded-products.csv) matched each backend's baseline exactly on all three commands and on moving frame 20 of both GPU traces.

The seeded checks use each backend's own RNG stream. The runner independently rounds and clips the detector output to 14 bits on the host, checks UInt16 padding, then resets the graph and reproduces its first frame. Separate Float32 and Float64 tests compare the EM register with a standalone normal draw and check the next draw after two steps and after reset.

The CPU selectors `ka-cpu`, `algorithm-graphs`, `detector-emccd`, `wfs-common` and `wfs-pyramid-bi-o-edge` passed 4,385 checks. Both GPU targets passed 251 focused checks each, covering the FFT layouts, captured sensor and detector replay, seeded noise and reset. The Radeon additionally passed eight local scratch-size and layout checks.

## Reproduction

The baseline was AOS `8beba00c` and the simulation inputs came from `adaptive-optics-simulations` at `321af0da`. The replay uses the production admission policy and reuses the [earlier GPI2 helpers](../2026-12-09-full-prefix/gpi2/replay.jl). The earlier experiment's train override runs only when that file is the entry point.

Julia 1.13.4 ran on a Ryzen 7 6800H with Julia, BLAS and FFT threads set to one. Timings used logical CPU 10. The CUDA environment used CUDA.jl 6.6.0 and KernelAbstractions 0.10.9. The AMD environment used AMDGPU.jl 2.9.2, KernelAbstractions 0.10.1, ROCm 7.2.1 and the gfx1030 override on physical gfx1035 hardware. The instrument environment supplied PipeWireAORTC 0.7.44 and AdaptiveOpticsSimPipeWireHIL 0.5.14. Proper was 0.4.4.

Use the backend project with the instrument project on the load path. Run the CPU reference first. For a before/after comparison, use this same harness with the backend projects pointing to each AOS revision. Profile separately with Nsight Systems CUDA graph node tracing or ROCprofiler kernel and memory-copy tracing.

```sh
export OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:$instrument_env:@stdlib"
mkdir -p "$out"/{cpu,cuda,amdgpu}
taskset -c 10 julia --startup-file=no -t1 --project="$cpu_env" replay.jl cpu "$simulations" "$out/cpu" - 1 1
taskset -c 10 julia --startup-file=no -t1 --project="$cuda_env" replay.jl cuda "$simulations" "$out/cuda" "$out/cpu" 128 32
HSA_OVERRIDE_GFX_VERSION=10.3.0 LD_LIBRARY_PATH=/opt/rocm/lib taskset -c 10 julia --startup-file=no -t1 --project="$amd_env" replay.jl amdgpu "$simulations" "$out/amdgpu" "$out/cpu" 128 32
```

[The profiling runner](trace.jl) takes the same GPU arguments with a separate output directory and final arguments `4 16`. Raw samples, resolved manifests, input hashes, traces and test logs are in the local workspace archive `../archives/aos-gpi2-20261209`.
