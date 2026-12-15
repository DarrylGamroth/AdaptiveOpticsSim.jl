# CPU propagation and optical train replay

These measurements cover warmed field propagation on a Ryzen 7 6800H
with Julia 1.13.5, FFTW.jl 1.10.0 and KernelAbstractions 0.10.9. Julia,
BLAS and FFTW each used one thread. Graph construction, compilation and
initial planning were outside the timers.

## Comparing CPU implementations

All three use FFTW. The differences are how the code applies the phase
and whether it reuses phase factors. The [layout benchmark](layouts.csv)
rotated the order of six cases over 18 repetitions. Every output matched
the dense reference byte for byte with zero warmed Julia allocations.

| Pointwise work | Phase source | 512² ms | 1024² ms |
| --- | --- | ---: | ---: |
| `prepared_ka` uses POCL on this CPU | Prepared quadrant | 3.69 | 20.06 |
| `prepared_julia_loops` uses a benchmark loop | Same quadrant | 3.38 | 19.91 |
| `prop_ptp` uses Proper's standard Julia loops | Two axes evaluated each call | 3.26 | 19.75 |

The table uses a tilted Gaussian with Float32 field and Float64 geometry.
The CSV includes a seeded random input and three layout controls. Reproduce
from Proper.jl at `3620f61` with the bench environment instantiated.

```sh
julia --startup-file=no -t1 --project=bench bench/julia/core/prepared_fft_layout.jl
```

## Changes and checks

The [revision comparison](replay.csv) used separate processes for Proper
`cc156f3` and `3620f61` with AOS based on `5d5a03af`. Each field digest
and integrated flux matched for all 13 cases. The input used a 1.57 µm
wavelength and 41.1 µm pitch. The raw train applied WTS, STW and PTP at
+9, −11 and +13 mm. Single WTS and STW calls used centered data.
The updated train allocated zero bytes, down from 128.

Process timings varied. The 1024² Float64 control took 59.93 and 94.42 ms
in separate runs. With alternating order on shared plans the two trials
gave 54.40 to 50.75 ms and 60.83 to 58.78 ms. The same alternating
comparison for Float32 separated FFT padding from pointwise workgroups.

| Side | Dense FFT, 16 × 16 ms | Padded FFT, 16 × 16 ms | Padded FFT, 256 × 1 ms |
| --- | ---: | ---: | ---: |
| 512 | 25.62 | 5.26 | 4.31 |
| 1024 | 109.29 | 25.61 | 22.04 |

The first two columns time the kernel sequence. The last includes public
argument checks. A 256 × 1 group traverses consecutive rows within a
column. Complete groups use this layout on dense CPU matrices. The padded
FFT storage costs one shared (n + 24) × n complex buffer. Each transform
copies back into the original live field.

The AOS train node also allocated 1,728 bytes restoring scalar geometry
by dynamic field name. With fixed names and the revised Proper, both
512² plane and lazy-axis caches allocated zero host bytes over 16 node
steps each. The installed Proper 0.4.6 passed all 319 standard train
checks but still allocated inside the train. The local pair passed 385
extended train checks and 343 shared-prefix checks. Proper passed 2,849
CPU checks, including the large-grid FFT comparisons.
