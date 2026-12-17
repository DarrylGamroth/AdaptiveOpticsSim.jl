# Lazy focal-plane optics and simulation coverage

AOS base `e9000811fb5a41a1ad5bcb4f1b7e52b24de4f6dc`, local main in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. The candidate includes the source
and test changes accompanying this report. Existing edits to REVIEW.md and the
untracked 2026-12-14 FFT results were outside this experiment. Simulation
checkout `63de4419a92e09246ae6fc34b3be38e4d4f11139` had local edits. We read the
working files. [Resolved nodes](coverage.csv) include hashes of the graph YAML.

## Which algorithms the simulations use

[coverage.jl](coverage.jl) expands the graphs with the RTC loader and each
configuration's settings. These are 153 node declarations across 49 selections
in eight configurations, including dark, calibration and alternative branches.
Many selections share nodes. Counts describe coverage and say nothing about
time spent in a node. Only GPI2 optical-reference and Copper production were
timed as complete graphs here.

| Simulation | Relevant computation | Where to measure next |
| --- | --- | --- |
| Classic | 480² multilayer atmosphere, Gaussian mirror, OPD sum, Shack–Hartmann and detector | Measure subaperture FFT input packing and the spot-to-detector write. Preserve the measured sampling. |
| Copper | Same atmosphere, mirror and OPD stages, then 480² Pyramid with 32 tilts and detector | Keep the batched transforms and measure traffic at the forward and inverse FFT boundaries. |
| GPI2 | 240² Pyramid with 24 tilts, woofer and tweeter, tip-tilt response and expansion, atmosphere, OPD sums, detector and frame layout | The configured optical-reference adds a Proper science relay. The pwfs-dm-planes variant supplies a complex field, so the OPD phase buffer can be omitted. |
| CAL2 | Three Proper optical trains with pixel integration | Profile the train output and pixel integration together. Count which input samples are reused or cropped before fusing any reads. |
| SPIDERS | Residual OPD, mirror, Proper and detector branches. Fitted and dual variants also use compiled paths. | Compare the same camera branch under the different configurations. Keep common path propagation and measured corrections distinct. |

Pyramid appears in nine selections. Bi-O-edge appears in none. The latter
is tested independently as a generic sensor. A next cross-instrument candidate
is the repeated validation pass in pixel integration. Any replacement must
still reject invalid flux outside the detector crop. Another is the common
atmosphere-to-pupil path. Only defer intermediate sums when no consumer
observes them, and preserve the order of floating-point additions.

## Single-plane propagation

[sensors.jl](sensors.jl) measures eight tilted Float32 pupils at padding two
with sharp and finite grey edges, plus Pyramid. It changes OPD, poisons the
output, checks flat and restored images against the corresponding backend
before the change, forces GC, warms the replay and verifies the final image.
The CPU executes prepared calls. Each GPU executes a captured graph and waits
for completion. Each cell gives median milliseconds before → after, six
blocks of three CPU or ten GPU frames. These are separate processes and
small differences can reflect system load. The centered GPU Pyramid uses
the unchanged batched algorithm and serves as a control.

| Sensor and pupil | [CPU before](before-cpu.csv) → [after](after-cpu.csv) | [CUDA before](before-cu.csv) → [after](after-cu.csv) | [Radeon before](before-amd.csv) → [after](after-amd.csv) |
| --- | ---: | ---: | ---: |
| Sharp 128² | 56.926 → 70.536 | 0.448 → 0.441 | 2.305 → 1.889 |
| Grey 128² | 55.592 → 69.205 | 0.451 → 0.435 | 1.930 → 1.722 |
| Pyramid 128² | 2.793 → 3.406 | 0.059 → 0.059 | 0.949 → 1.097 |
| Sharp 240² | 75.293 → 99.379 | 1.054 → 0.921 | 15.444 → 16.549 |
| Grey 240² | 73.891 → 97.201 | 1.042 → 0.912 | 16.156 → 17.795 |
| Pyramid 240² | 11.678 → 15.446 | 0.312 → 0.321 | 2.988 → 3.445 |

Host load changed between runs, and the unmodified Radeon control moved
by 15%. To check the direction of the change, [before](paired-before-amd.csv)
and [after](paired-after-amd.csv) also alternated blocks with one hardware
queue per process. Sharp edges went from 2.224 → 1.600 ms and 17.605 →
16.161 ms. Grey edges went from 2.206 → 1.801 ms and 17.542 → 18.053 ms.
The control moved by less than 2% at both sizes. This supports a small-grid
improvement. The larger grey case has no demonstrated speedup. Every candidate
block had zero host and device allocations. One paired Radeon baseline block
recorded 128 host bytes. This sensor driver did not record refresh timestamps.

A preliminary [paired CPU baseline](paired-before-cpu.csv) and
[fused prototype](paired-after-cpu.csv) shared CPU 6. The 240² Pyramid
median rose from 22.69 to 30.31 ms with substantial host jitter. To isolate
the input operation, [point_input.jl](point_input.jl) compares 40 alternating
pairs with the same FFTW plans, buffers and modulation. In the
[first trial](point-input-prototype.csv), staging in the inverse FFT
destination was faster in 39/40 pairs at 128² and 35/40 at 240². The
median paired penalty for fusion was 5.7% and 4.9%. The CPU therefore keeps
staging for Pyramid. Both strategies call the same padded FFT input routine.
The [final same-plan comparison](point-input.csv) confirmed the decision.
Staging won 37/40 and 29/40 pairs at 128² and 240² respectively. The median
ratios of fused time to staged time were 1.058 and 1.037. Both paths allocated
zero warmed bytes. The direct CPU runs in the table took 22–32% longer than
the earlier baseline, including the retained two-pass Pyramid calculation.
Host load was variable. The paired edge results also went in both directions
(−5% to +10%). There is no established CPU speedup.

The final sensor comparison gave identical Float32 test images on CPU and
Radeon. On CUDA the largest relative L₂ difference was 7.80 × 10⁻⁸ and
the largest relative total flux difference was 7.91 × 10⁻⁹. The numerical
tests use independent references as well as these before/after checks.

The two real edge profiles use 8N bytes instead of 32N² for four ComplexF32
planes. For a 240² pupil and N = 480 that saves 7,368,960 bytes. The smaller
OPD phase plane saves 1,382,400 bytes. Deferring two real blur images, one
complex FFT plane and a single-source staging stack saves a further 7,372,800
bytes for the centered single-source case. These are array payload counts.
They exclude FFT plan storage and do not measure DRAM bandwidth.

## Compact Pyramid coefficients

[graphs.jl](graphs.jl) retains a quadrant only when every reflected
coefficient matches the dense matrix exactly, including signed zeros.
The check uses centered indexing. Proper's existing FFT-order reflection
uses a different origin. The benchmark selects the representation during
preparation and uses the normal replay code. No approximation or extra
trigonometry is needed in the pixel loop. The prototype builds the dense
mask first, so peak preparation memory includes both representations.

The GPI2 mask shrinks from 7,372,800 to 1,843,200 bytes and Copper from
8,388,608 to 2,097,152 bytes. Each graph pair runs six alternating-order
blocks per representation with one CPU or six GPU steps per block.
Both graphs remain resident. In this mask experiment both CPU arms used the
initial fused input before the independent CPU staging comparison above.
Each cell gives median completed frame
milliseconds for dense → reflected coefficients.

| Graph | [CPU](graphs-cpu.csv) | [CUDA](graphs-cu.csv) | [AMDGPU](graphs-amd.csv) |
| --- | ---: | ---: | ---: |
| GPI2 | 294.539 → 309.298 | 3.842 → 3.845 | 36.607 → 47.489 |
| Copper | 308.844 → 311.055 | 4.947 → 4.939 | 59.847 → 72.435 |

**Keep the compact Pyramid representation benchmark-only.** CPU GPI2 lost
5%, and CUDA timings differed by less than 0.2%. The reflected view bypasses
the rocFFT dense-mask callback and triggers the separate mask path. Those
Radeon graphs took 30% and 21% longer. This comparison measures the whole
strategy change and cannot isolate the cost of the reflection arithmetic.

[Graph checks](graph-parity.txt) cover changing commands, exact reset and
identical dense and compact photon rates, pupil OPD, detector frames and
GPI2 relay intensity within each backend. Against the CPU, maximum relative
photon-rate L₂ errors were 3.10 × 10⁻⁶ on CUDA and 1.21 × 10⁻⁶ on AMDGPU.
Relative total flux errors were below 3.04 × 10⁻⁷. GPU capture covered
12/12 GPI2 nodes and 5/5 Copper nodes. No device allocations were measured.
All CPU and CUDA blocks and 23 of 24 Radeon blocks recorded zero host bytes.
Dense Copper block 1 on Radeon recorded 128 bytes with a change in the
AMDGPU memory-statistics timestamp. Eager GC remained enabled. Every
reflected block had zero host bytes.

## Reproduction

Julia 1.13.5, single Julia, BLAS and FFT threads, FFTW.jl 1.10.0,
Ryzen 7 6800H, CUDA.jl 6.6.0 on RTX 3080, AMDGPU.jl 2.13.1 on Radeon 680M
with system ROCm 7.2.1, default queues except for the paired sensor repeat and
`HSA_OVERRIDE_GFX_VERSION=10.3.0`. Proper 0.4.7, PipeWireAORTC 0.9.1 and
AdaptiveOpticsSimPipeWireHIL 0.6.1. Julia LTS 1.10 is outside project compat.

Use separate environments pointing at the baseline and candidate with the
same dependencies. Include the relevant GPU package, YAML, FITSIO, Proper,
PipeWireAORTC and AdaptiveOpticsSimPipeWireHIL. Run from AOS with one shared
scratch directory, selecting the matching environment for each device.
Run the CPU graph first to save reference images. Use the candidate's
drivers for both revisions.

```sh
here=benchmarks/results/platform/2026-12-17-lazy-optics
sim=../adaptive-optics-simulations
work=$(mktemp -d)
julia --startup-file=no --compiled-modules=existing --project="$app" "$here/coverage.jl" "$sim" "$work/coverage.csv"
# For each device cpu, cu and amd with the corresponding environments
julia --startup-file=no --compiled-modules=existing --project="$base" "$here/sensors.jl" "$device" before "$work"
julia --startup-file=no --compiled-modules=existing --project="$candidate" "$here/sensors.jl" "$device" after "$work"
julia --startup-file=no --compiled-modules=existing --project="$candidate" "$here/graphs.jl" "$device" "$sim" "$work"
```

For the sensor repeat use a fresh scratch directory. Start the two
`sensors.jl` commands concurrently with `PAIR_REVISIONS=1` in both processes.
Use `GPU_MAX_HW_QUEUES=1` on Radeon. The driver synchronizes them so only one
times a block at a time. Use `julia --startup-file=no --compiled-modules=existing
--project="$app" "$here/point_input.jl" "$work/point-input.csv"` to compare
the two CPU input strategies with a shared FFT plan.

Focused validation used the following selectors and the equivalent of
[checks.jl](checks.jl) in the respective GPU test environments.

```sh
julia --startup-file=no --compiled-modules=existing --project=. test/runtests.jl wfs-pyramid-bi-o-edge wfs-common ka-cpu
julia --startup-file=no --compiled-modules=existing --project=. test/testsets/pyramid_field_graph.jl
julia --startup-file=no --compiled-modules=existing --project="$gpu_tests" "$here/checks.jl" "$device"
```

The CPU load path also included the application environment for test dependencies.
The CPU selectors passed 3,094 assertions and the graph file passed 75.
The CUDA checks passed 1,161 and the AMDGPU checks passed 406. These include
Float32 and Float64 comparisons with dense independent edge masks, a weighted
FFT sum for both OPD and field inputs, live input changes after GPU capture,
geometry reuse across input types and reset. The CPU runs ordinary prepared
execution. Native capture applies to the GPU runs.

### AMDGPU refresh control

A repeat of the strict Pyramid smoke test measured 128 host bytes in one
captured step and failed its zero-byte assertion. The original test does
not record the refresh timestamp. A [controlled replay](refresh.jl) of the
same 8² sensor and aberrated OPD expired AMDGPU memory statistics on steps
1 and 7 with eager GC enabled. [Both refreshes](refresh.csv) allocated
128 host bytes each. All ten other steps allocated zero. Device allocations
were zero throughout and the output stayed identical. The experiment
reproduces the amount and identifies a backend exception to a blanket
zero-byte guarantee. The unchanged strict suite passed all 406 checks
on the final rerun after this control.

```sh
julia --startup-file=no --compiled-modules=existing --project="$amd_tests" "$here/refresh.jl" "$work/refresh.csv"
```
