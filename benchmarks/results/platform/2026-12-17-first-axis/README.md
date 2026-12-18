# First-axis pruning in prepared camera propagation

This is the camera follow-up to the [structured operator study](../2026-12-17-structured-operators/README.md).
It tests the four YAML branches with detector pixel integration used
in the [entrance study](../2026-12-17-pupil-entrance/README.md). It
excludes electronics, controller reconstruction, chopping coordination
and HIL transport. Each camera receives a staged complex pupil specified
by amplitude and OPD. No controller calibration is needed to generate
those inputs.

## Support and layout

For an unresampled p × p entrance on an even n × n wavefront the field
starts in raw FFT order. Column j maps to mod1(j − floor(p/2), n).
This leaves ceil(p/2) occupied columns at the beginning and floor(p/2)
at the end. All other columns are zero. A one-dimensional FFT of an
all-zero column is zero, so the two contiguous column views can be
transformed in place. The second axis mixes those columns and must
run at full width. All later transforms retain their original full
plans. No assumption about symmetry or the support of a diffracted
field is required.

The occupied width is a preparation-time property. Crop and padding
bounds never depend on the current phase or calibration modes. The
entrance clears the entire field on every frame and retains the
original padded real maps. A supplied sampling grid, an unrecognized
surface, a live OPD screen before propagation or a first primitive
without a forward transform keeps the full path. Apertures, lenses,
obscurations and finite scalar transmission preserve the bound.

| Camera | Field | Pupil | First-axis transforms omitted |
| --- | ---: | ---: | ---: |
| SPIDERS LLOWFS | 1024² | 102² | 922 (90.0%) |
| CAL2 SCC and unfringed SCC | 3072² | 240² | 2832 (92.2%) |
| CAL2 LLOWFS | 4096² | 240² | 3856 (94.1%) |

CUDA transforms the two column views in place, then uses a strided
transform. The CPU and Radeon transform the rows first, transposing
only the two occupied strips into contiguous storage and back. The
second FFT then runs along contiguous columns. Equal halves reuse one
plan and scratch buffer. At ComplexF32 the explicit scratch for the
three sizes above is 408 KiB, 2.8125 MiB and 3.75 MiB respectively.
Odd widths use separate strips for the unequal halves. These sizes
exclude any workspace internal to the FFT provider.

An [earlier Radeon attempt](full-transpose-amd.csv) transformed the
columns first, then transposed the entire field and back for the second
axis. At 3072² this required 72 MiB of scratch and took 17.93 ms for
the entrance and FFT against 12.35 ms dense. The full-plane approach
was discarded.

The new path is restricted to ComplexF32, n ≥ 1024 and 2 ≤ p ≤ n/4.
The existing accelerator train cache policy also has to accept the
device and shape. CPU keeps its ordinary per-surface execution after
the first drift. The implementation uses Proper's existing geometry
transitions and normalization in both cases.

The savings apply to the first axis of one transform. They are not a
percentage of whole-camera traffic. No hardware counters were used.

## Calibration scope

The simulation checkout at `63de4419a92e09246ae6fc34b3be38e4d4f11139`
has local edits. These observations describe the files in that checkout.

- CAL2's `calibration/optical.yaml` lists four spatial frequencies. Each
  contributes a sine and cosine. Both camera fits retain rank eight,
  with LLOWFS publishing 1–4 and SCC publishing 5–8.
  The RTC parameter YAML points to
  `generated/chopped-calibration-cred2-roi-f32-20261129`. The two
  reconstructor FITS arrays have 50,176 and 65,536 inputs respectively
  and four exact zero output rows each. The previous isolated MVM
  comparison used 1,048,576 inputs. Its measured speedups do not predict
  the speedup for the smaller regions or a wider mode basis.
- SPIDERS' `calibration/optical.yaml` explicitly describes an eight-mode
  prototype. The fitted SCC basis uses the same four frequency pairs.
  The dual calibration adds two centroid modes to the eight SCC modes.
  The LLOWFS camera timing here exercises optical propagation independently
  of those SCC reconstructor dimensions.

The benchmark uses a 64-term stress input in addition to a flat wavefront
and tilt. It combines sine and cosine for 32 distinct frequency pairs
with 80 nm RMS over the square sampling grid. One sine coefficient is
zero, leaving 63 nonzero terms. It tests sensitivity to
spatial structure. It cannot establish how many modes either controller
needs. A mode study would require a fresh interaction matrix at each
candidate bandwidth, an observability and noise-gain check, then held-out
residuals and contrast in closed loop. No calibration was changed.

## Measurement

[replay.jl](replay.jl) loads the configured plant with the RTC YAML
loader. CAL2 receives a unit disk and SPIDERS retains the configured
pupil amplitude. Flat and tilted (400 nm per grid width along x,
−160 nm along y) outputs use the unmodified CPU checkout as reference.
The mixed pattern compares with a dense execution on the same backend.
All comparisons cover the complex field before intensity conversion,
the integrated image and its total flux. The limits are 3 × 10⁻⁵ for
both relative L₂ errors and relative absolute flux difference.

The paired control shares the candidate's field, live inputs, context
and products. It runs the ordinary CPU train or the GPU train with
its original dense forward plan. Each pair runs sequentially with
alternating order across four blocks. GPU graphs capture both nodes,
including the detector pixel integration. Each step waits for completion.
The isolated timing includes entrance formation and the forward FFT.
It excludes the fixed surfaces, subsequent propagation and detector.
No input staging, validation readback, preparation or capture is timed.

Camera calls per block are 4 on CPU and 16 on each GPU for SPIDERS.
For each CAL2 camera they are 1 on CPU and Radeon, 5 on CUDA. The
isolated timing uses 2 calls per block on CPU and 24 on GPU. CUDA
also runs a separate warmup block after validation. Each CSV row
reports host allocation bytes and device allocation calls for the
block and the individual elapsed times in ns. The table uses the
median of block medians. Wins count blocks with a lower candidate
median. The separate [baseline CPU run](before-cpu.csv) used the
tilted pupil to save reference products. Its times are excluded
from the paired results.

### CPU phase application

The [first CPU attempt](joins-cpu.csv) used the same prepared propagation
joins as the GPUs. The entrance plus FFT ran 58–74% faster, but whole
camera medians ranged from 4.4% faster to 2.8% slower. The SPIDERS
camera was slower in three of four pairs.

[drift.jl](drift.jl) compares just the first drift, starting from
identical FFT-ordered complex fields and input geometry. It uses the
entrance spacing and first distance of the two prescriptions. The two
larger cases start after a lens. All methods use the same FFT workspace.
Restoring the field and geometry is outside the timed region. Results
are [six alternating measurements](drift.csv) per method in ms, reported
as medians. All fields agreed with ordinary propagation within relative
L₂ error 3 × 10⁻⁵.

| Grid | Ordinary | Pruned with prepared joins | Pruned with contiguous phase vectors |
| --- | ---: | ---: | ---: |
| 1024² | 16.425 | 18.844 | 11.991 |
| 3072² | 321.726 | 299.340 | 200.606 |
| 4096² | 516.294 | 491.559 | 337.409 |

The first 1024² measurement of the rejected joins variant allocated
192 host bytes. All other measurements recorded zero. The retained
CPU strategy expands each nonempty phase to two full vectors at
preparation and uses Proper's contiguous CPU phase loop. The extra
storage is linear in side length. It retains the transfer's forward
scale and the original normalization after the transform. The first
drift timings support this choice without attributing all variation
in the much longer camera runs to the phase implementation.

## Paired results

The table gives dense → pruned times in milliseconds. Negative changes
indicate shorter elapsed times.

| Backend | Camera | Entrance + FFT | Change | Wins | Camera | Change | Wins |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU | SPIDERS LLOWFS | 8.6316 → 3.7257 | -56.8% | 4/4 | 199.4452 → 196.4149 | -1.5% | 4/4 |
| CPU | CAL2 SCC | 146.6229 → 41.4329 | -71.7% | 4/4 | 10070.9681 → 9884.9024 | -1.8% | 3/4 |
| CPU | CAL2 LLOWFS | 383.5014 → 104.3339 | -72.8% | 4/4 | 19355.7914 → 16364.9915 | -15.5% | 4/4 |
| CPU | CAL2 unfringed SCC | 249.3705 → 68.3142 | -72.6% | 4/4 | 19836.0711 → 19354.3845 | -2.4% | 2/4 |
| CUDA | SPIDERS LLOWFS | 0.0879 → 0.0679 | -22.8% | 4/4 | 1.7400 → 1.7261 | -0.8% | 4/4 |
| CUDA | CAL2 SCC | 0.7493 → 0.5478 | -26.9% | 4/4 | 56.8226 → 56.5974 | -0.4% | 4/4 |
| CUDA | CAL2 LLOWFS | 1.4062 → 1.0420 | -25.9% | 4/4 | 86.3096 → 85.8076 | -0.6% | 4/4 |
| CUDA | CAL2 unfringed SCC | 0.7469 → 0.5491 | -26.5% | 4/4 | 56.7086 → 56.5014 | -0.4% | 4/4 |
| AMDGPU | SPIDERS LLOWFS | 1.4457 → 0.6805 | -52.9% | 4/4 | 32.7828 → 32.2250 | -1.7% | 4/4 |
| AMDGPU | CAL2 SCC | 11.6222 → 4.7293 | -59.3% | 4/4 | 833.7487 → 828.3729 | -0.6% | 4/4 |
| AMDGPU | CAL2 LLOWFS | 20.7571 → 7.8040 | -62.4% | 4/4 | 1260.8307 → 1249.1842 | -0.9% | 4/4 |
| AMDGPU | CAL2 unfringed SCC | 11.5252 → 4.6031 | -60.1% | 4/4 | 829.8587 → 820.6411 | -1.1% | 4/4 |

The isolated operation improved in every pair. The next propagation
and every later FFT remain dense. The GPU camera improvements were
0.4–0.8% on CUDA and 0.6–1.7% on Radeon. The cameras ran individually.
These numbers do not predict a change in closed-loop cadence.

The CPU camera results are sensitive to system load. In particular,
the four dense 4096² LLOWFS steps ranged from 15.3 to 24.0 seconds
as host load increased. The difference between camera medians is
much larger than the measured first-drift saving there. Use the first
drift comparison to estimate the operator cost and treat the full CPU
camera deltas as observations on a shared host. Unfringed SCC split
the CPU pairs evenly, so its whole-camera change is inconclusive.

### Numerical checks

Maximum [relative errors](parity.csv) over the four cameras are shown
below. Flat and tilted inputs compare across backends. The 64-term
input isolates the change within each backend.

| Backend | Reference | Field | Image | Flux |
| --- | --- | ---: | ---: | ---: |
| CPU | original CPU | 1.279e-06 | 3.304e-07 | 3.063e-08 |
| CPU | same device dense | 9.650e-07 | 2.934e-07 | 3.321e-08 |
| CUDA | original CPU | 7.244e-06 | 1.062e-05 | 1.001e-05 |
| CUDA | same device dense | 9.777e-07 | 2.781e-07 | 2.127e-08 |
| AMDGPU | original CPU | 1.998e-06 | 2.577e-06 | 2.585e-06 |
| AMDGPU | same device dense | 1.078e-06 | 3.054e-07 | 4.488e-08 |

### Allocation and reset checks

[CPU](after-cpu.csv) recorded zero host bytes for all 28 warmed camera
steps per implementation and the isolated FFTs. [CUDA](after-cu.csv)
recorded zero host bytes and zero device allocation calls across 124 warmed camera steps per implementation and
all isolated FFT blocks. A first timing attempt after the CUDA tests
reported 16 host bytes across its first 16 SPIDERS graph calls. The
[separate CUDA warmup](warmup-cu.csv) in the standalone rerun recorded
16 host bytes on each of the two CAL2 SCC graph variants and 288 on
the isolated SCC FFT, zero on the other blocks. The source of these
transient allocations was not isolated.

[Radeon](after-amd.csv) recorded zero device allocation calls throughout.
All 61 blocks without a memory-statistics refresh had zero host bytes.
The three blocks with a refresh recorded 128 bytes each. These were
the candidate SCC camera, dense LLOWFS camera and candidate LLOWFS
isolated FFT, all on CAL2. Both camera implementations ran 76 steps.
This matches the [forced refresh control](../2026-12-17-lazy-optics/README.md#amdgpu-refresh-control)
with AMDGPU eager GC enabled. A strict zero-host-byte guarantee across
refreshes is still unmet.

The focused checks passed on CPU (32), CUDA (30) and Radeon (32).
CUDA uses no transpose scratch and omits two identity checks.
The graph tests check that the current output and retained padded maps
clear on reset and that the original flat input reproduces its image
exactly. The focused tests also use asymmetric live inputs and poison
the field and destination between the independent ordinary reference
and replay. They exercise odd and even widths, a transfer pair and a
waist transition, scratch reuse, the support guards and a second drift.

## Reproduction

The integration was tested in the existing AdaptiveOpticsSim.jl checkout
on local main at `d7dc5a9b72292f268d176975db6c187cbf61a27e` plus the
extension changes in this study. A source archive of that commit was
used for the dense reference. Pre-existing REVIEW.md edits and the
fft-pairs and propagation-traffic studies were left alone. Verify the
[configuration and calibration digests](inputs.sha256) against the
simulation checkout above.

The host was a Ryzen 7 6800H with an RTX 3080 and integrated Radeon
680M. Julia 1.13.5 ran with one Julia, BLAS and FFTW thread. AOS requires
Julia 1.13, excluding the 1.10 LTS. The application projects used
FFTW.jl 1.10, KernelAbstractions 0.10.9, Proper 0.4.7
(`9df4ed4b596f5a2ee1cf9bae1c08659dec848094`), PipeWireAORTC 0.9.1,
AdaptiveOpticsSimPipeWireHIL 0.6.1, FITSIO and YAML, with CUDA.jl 6.6.0
or AMDGPU.jl 2.13.1 and ROCm 7.2.1. Use a fresh writable directory for
the reference fields and CSVs. Set `baseline` to an application project
pointing at the source archive, `app` to the CPU/CUDA application project
and `amd_app` to its Radeon counterpart. Both after projects must point
at the checkout containing the pruned plan.

```sh
here="$PWD/benchmarks/results/platform/2026-12-17-first-axis"
simulations="$PWD/../adaptive-optics-simulations"
(cd "$simulations" && sha256sum -c "$here/inputs.sha256")
work=$(mktemp -d)
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
run_camera() {
    julia --startup-file=no --compiled-modules=existing --project="$1" \
        "$here/replay.jl" "$2" "$3" "$simulations" "$work" > "$work/$3-$2.log"
}
julia --startup-file=no --compiled-modules=existing --project="$app" \
    "$here/drift.jl" "$work/drift.csv"
run_camera "$baseline" cpu before
run_camera "$amd_app" amd after
run_camera "$app" cu after
run_camera "$app" cpu after
```
