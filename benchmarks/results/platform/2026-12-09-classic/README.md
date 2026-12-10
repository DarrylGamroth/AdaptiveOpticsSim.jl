# REVOLT Classic GPU frame replay

The five-node production graph takes a moving atmosphere through the HSDM277 mirror, pupil composition, Shack–Hartmann sensor and CMOS detector. The [replay](../2026-12-09-full-prefix/classic/replay.jl) reads the authored 480 × 480 pupil, 352 × 352 camera, 2 ms model period and 1.896 ms exposure from the Classic instrument and simulation files at `321af0da7231597ce1a279a67e7607f76213a5e4`. The baseline is AdaptiveOpticsSim `161b2240cf7e17764fc19aa92845a02c7155bf61`. The measured source diff under `src/` has SHA-256 `9c5b087788d1ec5143e2a4250e33c97812e4b797b16ca728af438f5fa89997fa`.

## Device work

| Per completed frame | RTX 3080 before | RTX 3080 after | Radeon 680M before | Radeon 680M after |
| --- | ---: | ---: | ---: | ---: |
| Kernel dispatches | 36 | 24 | 41 | 27 |
| Native CUDA memset nodes | 1 | 0 | — | — |
| ROCclr fill dispatches included above | — | — | 2 | 0 |
| Camera readback, bytes | 495,616 | 495,616 | 495,616 | 495,616 |
| Mirror command upload, bytes | 1,108 | 1,108 | 1,108 | 1,108 |

The [four traces per case](trace-counts.csv) cover whole frames 65–68. Each had one transfer in each direction. Only the Float32 camera image and the 277 Float32 commands crossed the host boundary. Internal buffers stayed resident on the device. Device kernels still copy data between distinct owners, including the mirror surface and the graph output. The AMDGPU count includes the ROCclr copy kernel used for the command.

- Atmosphere replay samples two screens per launch and applies the pupil in the final pass. The five layers retain their native and low-frequency order. Extract, accumulate and replay share one periodic bilinear sampler. The ten former samples and mask took eleven launches. They now take five.
- The mirror uses a prepared inverse actuator map to write every grid element, including the inactive sites, in one pass.
- Single-source Shack–Hartmann sampling evaluates |F|² / pad² for the FFT cells covered by each detector pixel before applying overlap weights. This avoids writing the full 120 × 120 × 256 Float32 intensity stack each frame (14.0625 MiB). The FFT field and sampled spots remain available. The workspace still reserves intensity storage for other source paths.
- Detector photon sampling includes the input scaling. Readout noise uses the same counter sampler directly at each pixel. One final pass applies post-readout gain and ADC conversion and writes the retained and published products. Each stochastic stage still advances its draw counter separately.

A prototype sampled all ten screens in one kernel. In the CUDA trace, the screen kernels alone averaged 264.9 µs per frame, up from 80.9 µs. Pairs averaged 62.2 µs. The corresponding Radeon values were 519.4, 810.0 and 725.1 µs. These are sums of profiled kernel durations over four frames divided by four. Pairing improved on the baseline on both devices and kept the implementation common.

## Warmed service time

One synchronous frame includes graph completion, camera staging, and adoption of the next command. The first frame uses the zero command. Actuator one then alternates ±10 nm. There is one frame in flight. PipeWire transport, the external controller and pacing are excluded. The measurements describe offline service time.

The two comparisons on each GPU ran in opposite orders. Each fresh Julia process warmed 64 frames, timed four consecutive groups of 512, primed the allocation probe and measured a separate 512 frames. [Per-run results](runs.csv) retain the trial medians by process. [Pooled quantiles](pooled.csv) use all 4,096 raw service times for each GPU and version.

| GPU | Median before → after (ms) | Median reduction | p95 before → after (ms) | p99 before → after (ms) | Maximum before → after (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| RTX 3080 | 0.668 → 0.572 | 14.4% | 0.741 → 0.593 | 0.880 → 0.608 | 3.439 → 0.662 |
| Radeon 680M | 7.817 → 6.287 | 19.6% | 12.074 → 6.624 | 22.125 → 6.826 | 200.561 → 9.226 |

Both comparisons improved the median on each device. The Radeon baseline medians varied from 7.149 to 8.320 ms and the optimized medians from 6.166 to 6.343 ms. The baseline included a 200.561 ms outlier. Timing alone cannot attribute that outlier or the full change in tail latency to the kernels. Every optimized CUDA frame completed inside the 2 ms model period. Every Radeon frame took longer than 2 ms.

Each optimized run measured zero Julia and device allocations and zero allocated bytes over the full 512-frame probe. The second Radeon baseline probe recorded seven Julia allocations totaling 112 bytes. All remaining baseline counters were zero. These counters cover Julia GC accounting and the backend package allocation statistics. They do not measure private driver reservations.

## CPU and baseline comparisons

After timing, the [CPU checks](parity.csv) use 12 consecutive frames after reset. The scalar atmosphere starts from a copy of each realized phase screen and independently advances wind and renders the pupil. Downstream checks feed the GPU atmosphere OPD and preceding command to the CPU calibration graph. This isolates mirror, pupil composition, the complex lenslet FFT fields, photon rates and integrated flux. The first baseline run on each GPU preceded the independent atmosphere check, so its atmosphere column is empty. All screen copies for validation occur outside the measured frames.

| Largest relative error in either optimized run | RTX 3080 | Radeon 680M |
| --- | ---: | ---: |
| Atmosphere OPD, ℓ₂ | 3.71 × 10⁻⁷ | 0 |
| Mirror and composed pupil OPD at matched inputs, ℓ₂ | 0 | 0 |
| Complex lenslet fields, ℓ₂ | 1.84 × 10⁻⁷ | 1.65 × 10⁻⁷ |
| Photon-rate image, ℓ₂ | 1.01 × 10⁻⁷ | 1.11 × 10⁻⁷ |
| Integrated photon rate | 2.43 × 10⁻⁸ | 2.55 × 10⁻⁸ |

The noiseless ADC comparison uses each backend's calibration graph. At most one pixel in a frame differed from CPU by one count. The production detector uses backend-specific random streams. Both GPUs passed the comparison against a CPU detector driven by the same photon-rate maps. The replay checks residual mean, variance and zero fraction for dark and illuminated pixels separately.

[Seeded outputs](seeded-products.csv) compare the first four production frames after another reset against the same GPU before the changes. All four noisy camera images and mirror surfaces matched bit for bit on both GPUs. All five Radeon products matched bit for bit. CUDA atmosphere and pupil OPD changed by at most 5.69 × 10⁻¹³ m. The largest CUDA photon-rate image relative ℓ₂ change was 8.95 × 10⁻⁸.

## Reproduction

The host ran Julia 1.13.4 on a Ryzen 7 6800H with one Julia, BLAS and FFT thread. Timed runs used logical CPU 10. CUDA.jl 6.6.0 used CUDA 13.5 and KernelAbstractions 0.10.9. AMDGPU.jl 2.9.2 used ROCm 7.2.1, KernelAbstractions 0.10.1 and `HSA_OVERRIDE_GFX_VERSION=10.3.0` on the physical gfx1035 device. The HIL and instrument packages were AdaptiveOpticsSimPipeWireHIL 0.5.14 and PipeWireAORTC 0.7.44.

Use the [Classic environment and replay commands](../2026-12-09-full-prefix/classic/README.md#reproduction) with the package checkout selected in the active backend project and a fresh output directory for each run. To collect device activity, substitute [trace.jl](trace.jl) for the timed driver. Use Nsight Systems with CUDA graph node tracing and CUDA profiler API capture, or ROCprofiler with kernel, memory-copy, HIP and marker tracing in selected regions. Correlate HIP copy calls with ROCclr copy kernels as well as native memory-copy activities.

The local archive at `../archives/aos-classic-20261209` retains the source diff, resolved environments, raw samples, traces, saved products, analysis scripts and test logs. The [CPU selectors](../../../../test/runtests.jl) were `ka-cpu algorithm-graphs ingaas-detector-node atmosphere wfs-shack-hartmann` (3,535 checks). The [GPU checks](../../../../test/runtests_gpu_target_common.jl) exercised atmosphere coordinates and reset, graph replay, Shack–Hartmann sampling, detector replay, Poisson sampling and counter sequences (472 checks per GPU). The standalone [CUDA atmosphere diagnostic](../../../profile_gpu_kernel_patterns_cuda.jl) also passed CPU parity and repeated graph execution.
