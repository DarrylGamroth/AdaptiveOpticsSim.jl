# Prepared optical propagation on three instrument replays

The SPIDERS comparison changes how AOS executes the 20 authored operations from the entrance pupil through the Lyot plane. Both versions use the same pupil, physical DM inputs, branch suffixes, pixel integration, and camera responses. The candidate uses Proper’s existing train preparation for all 20 steps, including the live DM at step 9. The deliberately mismatched DM submission still runs the independent branches. Only the benchmark selects the candidate.

| Instrument | Optical path in the simulation | What the comparison measures |
| --- | --- | --- |
| SPIDERS | Three 1.55 µm paths share a 1024 × 1024 complex field at the Lyot plane. | Ordinary versus prepared execution of the complete shared prefix, through both camera callbacks. |
| REVOLT Classic | A single Shack–Hartmann sensor converts the atmosphere-plus-mirror pupil OPD into lenslet spots and a CMOS frame. | Native frame cost and numerical agreement at the configured 480-point pupil sampling. The graph contains no Proper train. |
| GPI 2.0 | The configured `optical-reference` graph contains a single 1.55 µm science relay. The optional `pwfs-dm-planes` graph propagates a separate 750 nm guide-star relay with live DM screens. | Ordinary versus prepared execution of each single relay in the graph that declares it. |

The simulator checkout is `adaptive-optics-simulations@321af0da`. The AOS baseline is `b226f46a`. Each CPU reference uses the same instrument prescription and physical inputs as its GPU replay. Frame boundaries differ between instruments, so the timing comparisons below are within an instrument and GPU. These are software parity checks against CPU simulation.

## SPIDERS warmed frame time

| GPU | Timed frames per variant | Median, ordinary → prepared | Change | p95, ordinary → prepared |
| --- | ---: | ---: | ---: | ---: |
| RTX 3080 | 1,200 | 4.641 → 4.058 ms | −12.56% | 4.671 → 4.120 ms |
| Radeon 680M | 256 | 75.970 → 72.003 ms | −5.22% | 80.914 → 76.593 ms |

Each version ran in two fresh processes per GPU, with the order reversed on the second pair. The prepared prefix reduced median latency in every pair. Each process also measured 32 separate warmed submissions. All 256 probes across the ordinary and prepared variants reported zero host and device allocations. [Per-process timing](spiders/frame-blocks.csv) · [Pooled timing](spiders/frame-summary.csv) · [Allocation samples](spiders/frame-allocations.csv)

## Classic native frame time and numerical agreement

| GPU | Timed lockstep frames | Median | p95 | Host / device bytes across 512 additional frames |
| --- | ---: | ---: | ---: | ---: |
| RTX 3080 | 2,048 | 0.664 ms | 0.687 ms | 0 / 0 |
| Radeon 680M | 2,048 | 7.223 ms | 7.370 ms | 0 / 0 |

The streamed CPU control took 32.343 ms at the median over 192 frames. Across 12 matched atmospheric and mirror inputs on each GPU, maximum relative L2 errors against CPU were 1.84 × 10⁻⁷ for the complex lenslet fields and 1.11 × 10⁻⁷ for the photon-rate image. The maximum relative error in total photon rate was 2.62 × 10⁻⁸. The noiseless CMOS comparison had one pixel differ by 1 ADU on CUDA and matched exactly on AMDGPU. Both production CMOS runs passed the separate dark and illuminated pixel statistics checks. [Classic replay](classic/README.md)

## GPI 2.0 single-relay comparisons

Each row pools 128 complete graph steps per variant over two blocks in opposite order. The configured science graph captured 12 nodes, and the optional guide-star graph captured 13.

| GPU | Relay | Median, ordinary → prepared | Change | p95, ordinary → prepared |
| --- | --- | ---: | ---: | ---: |
| RTX 3080 | Science | 4.167 → 3.856 ms | −7.47% | 4.193 → 3.874 ms |
| RTX 3080 | Guide star | 4.108 → 3.899 ms | −5.09% | 4.132 → 3.913 ms |
| Radeon 680M | Science | 70.518 → 70.018 ms | −0.71% | 71.622 → 71.516 ms |
| Radeon 680M | Guide star | 69.099 → 69.259 ms | +0.23% | 70.266 → 70.828 ms |

CUDA reduced the median in both orders for both relays. On the Radeon, the science-relay reduction shrank from 1.01% in the first order to 0.08% in the reverse order. The guide-star relay took 0.39% and 0.01% longer in those orders. These two blocks establish little timing benefit for the Radeon at this grid size.

Across 256 warmed GPI 2.0 allocation probes, every device counter was zero. One ordinary Radeon guide-star frame recorded 112 host bytes in seven allocations. All other probes recorded zero host bytes, including every prepared frame.

At flat, positive and negative mirror commands, the largest prepared-versus-CPU errors across both graphs and GPUs were 2.74 × 10⁻⁶ relative L2 for raw complex fields, 2.98 × 10⁻⁶ relative L2 for images and 1.61 × 10⁻⁶ relative error for total image flux. The field check retains phase at the final science surface and at both sampled guide-star planes. On the Radeon all sampled prepared fields and images matched ordinary propagation exactly. [GPI 2.0 replay and per-block results](gpi2/README.md)

## Frame boundaries

- **SPIDERS** measures a complete matched external-pupil submission through the two camera callbacks. Both variants propagate the same 1024² grid. The prepared prefix holds 58.17 MiB of coefficients and index storage by the train planner’s accounting. The RTX 3080 already prepares this plan under its existing device policy. On the Radeon 680M, the benchmark explicitly prepares the prefix within the same 128 MiB budget. Warmed allocation counts exclude this preparation. [SPIDERS method and results](spiders/README.md)
- **REVOLT Classic** measures a complete lockstep frame, including staging the camera image on the host and adopting the next mirror command. CPU parity uses the same realized atmosphere screen, then compares the mirror, pupil, complex lenslet fields, photon-rate image and photon sum. The production CMOS uses a separate statistical comparison. [Classic method and results](classic/README.md)
- **GPI 2.0** measures a complete graph step with the authored moving atmosphere and fixed command during timing. Offline parity runs use matched phase screens and compare the configured science field and intensity or the guide-star relay’s complex fields, along with the pyramid photon-rate image and total flux. [GPI 2.0 method and results](gpi2/README.md)

## SPIDERS numerical agreement

The field error uses the complex samples directly, retaining global phase. Flux uses the sum over the entire image. Each GPU and execution mode checked three matched fork fields, two independent branch fields after a deliberate DM mismatch, eleven optical images and eight detector frames.

| Prepared SPIDERS versus CPU, maximum relative error | RTX 3080 | Radeon 680M |
| --- | ---: | ---: |
| Shared complex field, L2 | 3.14 × 10⁻⁶ | 2.96 × 10⁻⁶ |
| Optical or detector image, L2 | 3.44 × 10⁻⁶ | 2.36 × 10⁻⁶ |
| Image total flux | 2.68 × 10⁻⁶ | 6.26 × 10⁻⁷ |

The raw Radeon fields matched ordinary propagation byte for byte. On CUDA, the largest change in a fork field relative to ordinary propagation on the same device was 3.61 × 10⁻⁷. Both independent branch fields matched their ordinary GPU values byte for byte on each device. [Per-field comparisons](spiders/field-comparisons.csv) · [Direct comparisons between variants](spiders/field-deltas.csv) · [Image and flux comparisons](spiders/image-comparisons.csv)
