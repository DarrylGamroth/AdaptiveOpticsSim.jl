# CPU pipeline replay after AOS 0.4.21

The [simulation harness](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/benchmarks/cpu-pipelines)
ran on rtc (Ryzen 9 9950X3D, Linux x86-64, CPUs 8–15, Julia 1.13.5,
eight default threads, no interactive pool, one BLAS thread). Reference
packages were AdaptiveOpticsSim 0.4.21, Proper 0.4.9 and HIL 0.6.3.
The [profile driver](../2026-12-23-cpu-pipelines/replay.jl) produced
the FFTW wisdom. Follow the [export and environment instructions](../2026-12-23-cpu-pipelines/README.md)
with these versions. All timings exclude compilation and preparation.
The offline steps use changing commands without a live transport or RTC.

## External pupil intensity validation

For [#493](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/493)
the SPIDERS reference median across three 20-tick windows was 27.971 ms.
The profile contained 12 samples in host intensity validation over 420
step samples. Signed FFT propagation and phase products still dominated.

[Paired replay](intensity.jl) alternates execution order each pair. It
selects the original generic predicate or the dense reduction within one
process, with the same FFTW wisdom and eight native FFT threads. From the
simulations root use a project with this AOS revision and run

```sh
taskset -c 8-15 env CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t 8,0 --startup-file=no \
  --project="$project" "$results/intensity.jl" scan.csv "$wisdom/spiders.wisdom" "$conf"
```

| Work | Pairs | Original median µs | Dense median µs | Faster pairs |
| --- | ---: | ---: | ---: | ---: |
| 512² Float32 valid image | 200 | 148.96 | 6.69 | 200 |
| 512² Float64 valid image | 200 | 77.14 | 14.81 | 200 |
| SPIDERS source tick | 120 | 28,161 | 27,415 | 112 |

The complete tick median fell 2.65%, with p95 moving from 30.253 to
28.605 ms. Both streams emitted identical SCC and LLOWFS images on
every tenth tick with the expected chop sequence. Both paths allocated
zero measured Julia heap bytes per timed call. Invalid dense images
now traverse the entire array. The validation boundary, response overflow
check and generic array predicate are unchanged.
