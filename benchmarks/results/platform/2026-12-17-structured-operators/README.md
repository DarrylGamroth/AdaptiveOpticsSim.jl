# Exact support in propagation and calibrated matrix products

Benchmark only, after the [pupil phase change](../2026-12-17-pupil-entrance/README.md).
The two experiments address different problems. Fourier propagation has
known zero input columns before the first transform. A controller may
have exact structural zeros in its fixed linear map. Neither property
requires an amplitude cutoff or an approximation to small coefficients.

## First Fresnel drift

[fft.jl](fft.jl) evaluates a square-grid drift in centered spatial coordinates.

```text
E₂ = IFFT₂(FFT₂(E₁) .* H)
H[i,j] = h[i] h[j]
h[i] = exp(−i π λ z fᵢ²)
```

The input is a p × p complex pupil inside an n × n grid. It has a
nonuniform amplitude, a 12 mm width, λ = 1.55 µm and z = 40 mm. The
512² case tests odd support. The other sizes match SPIDERS LLOWFS and
CAL2 SCC entrance dimensions. These are operator timings with synthetic
fields. They exclude instrument optics, detector and coordination.

Each variant includes zero padding, the two transforms, transfer
multiplication, inverse scaling and restoration of the original layout.
All use ComplexF32. The complex axis factors were computed from Float64
geometry, rounded to ComplexF32 and shared by all variants. The native
path uses the AOS Fresnel operation with a full transfer table. The
axes variant reconstructs H via the existing separable transfer. The
strided variant also transforms only p columns, expands into the full
grid and transforms along dimension two. Its inverse is native.

The transposed pair uses four contiguous axis plans and two transposes.
The pruned pair changes only the first input and transpose. It uses an
n × p strip, transforms those p columns and restores the missing zeros
when transposing. On GPU this reuses the [Pyramid transpose](../../../../src/backends/fft_transpose.jl)
with a padding offset. CPU uses a blocked transpose. Both transposed
variants multiply by Hᵀ in frequency order and share the same inverse
normalization. The separate CPU measured control uses FFTW.MEASURE for
both 2D plans and a dense transfer. The other CPU plans use FFTW's
default estimate. Plan construction time is excluded.

### Traffic and limits

At 3072² a dense transfer occupies 72 MiB and one axis occupies 24 KiB.
The pruned first axis transforms 240 columns instead of 3072. Its input
strip takes 5.625 MiB. A single read and write of those columns saves
132.75 MiB relative to a full-width first axis. This models logical traffic.
DRAM transactions were not measured. FFT libraries can make multiple
passes. The prototype still allocates a full transposed spectrum plus
the strip in preparation. It does not reduce the size of the inverse.

The zero columns must be guaranteed by preparation. Pointwise masks
and finite phase multipliers preserve support. Interpolation, offsets,
field additions and subsequent drifts need their own proof. In particular
[atmospheric illumination](../../../../src/atmosphere/layered_fresnel.jl)
starts across the full periodic domain. A telescope pupil at the receiver
cannot justify pruning that first transform. The Proper camera entrance
stores its field in wrapped FFT order. An integration there must account
for the split support around index one and preserve both retained maps.

### Paired FFT timings

Times are milliseconds. The final column compares pruning against the
same transposed pair at full width, with faster blocks in parentheses.

| Backend | n × p | Native | Axes | Strided | Transposed | Pruned | Measured 2D | Pruning change |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU | 512x63 | 26.2109 | 23.6388 | 22.8416 | 5.9435 | 4.4154 | 3.4449 | -25.7% (6/6) |
| CPU | 1024x102 | 103.7069 | 105.0150 | 103.1467 | 26.1475 | 20.7973 | 16.9220 | -20.5% (6/6) |
| CPU | 3072x240 | 1189.9326 | 1214.3728 | 1169.2992 | 325.1668 | 236.6913 | 259.6584 | -27.2% (6/6) |
| CUDA | 512x63 | 0.0352 | 0.0347 | 0.0351 | 0.0396 | 0.0372 | — | -6.1% (6/6) |
| CUDA | 1024x102 | 0.1903 | 0.1778 | 0.1625 | 0.2226 | 0.1796 | — | -19.3% (6/6) |
| CUDA | 3072x240 | 1.8906 | 1.7848 | 1.6054 | 1.9076 | 1.5002 | — | -21.4% (6/6) |
| AMDGPU | 512x63 | 0.7203 | 0.5994 | 0.7077 | 0.6208 | 0.4397 | — | -29.2% (6/6) |
| AMDGPU | 1024x102 | 3.5819 | 3.4238 | 5.6623 | 2.7391 | 2.0852 | — | -23.9% (6/6) |
| AMDGPU | 3072x240 | 31.2557 | 29.7560 | 133.5211 | 30.4811 | 24.7383 | — | -18.8% (6/6) |

For 3072², pruning beat measured 2D FFTW by 8.8% in the median and
five of six blocks. At 512² and 1024² measured FFTW was faster. On
CUDA the native pair with axes was fastest at 512² and the strided
variant won at 1024². The pruned pair beat native with axes at 3072²
by 16.0%. Radeon favored pruning at every size, saving 16.9–39.1%
against native with axes. Striding the second axis on Radeon cost
133.5 ms at 3072². Reducing arithmetic alone does not predict latency.

The [parity checks](fft-parity.csv) compare flat, tilted and restored
fields to the CPU native result with the field and strip poisoned before
each call. The largest relative field and intensity errors were
4.68 × 10⁻⁷ and 4.31 × 10⁻⁷. The largest flux error relative to the
input pupil was 4.37 × 10⁻⁷. All GPU cases used captured replay with
zero measured host bytes and zero device allocation calls. CPU recorded
16 host bytes in each of the first 512² native and axes blocks, zero
in all other blocks. The pruned path recorded zero on all three targets.

The next application test should use a compact input in a prepared
first drift with guaranteed support, retaining the existing full-field
fallback. Compare against the best existing layout and include
workspace, preparation and graph timing before changing selection.
The current Proper camera path has its own CPU padding and GPU planning
policies. Its performance requires a separate paired camera replay.

## Linear algebra and calibration

[The inventory](inventory.csv) counts exact zeros and unit rows in
local calibration artifacts. Each SHA-256 identifies the actual file.
Rows are outputs. A unit row has a single nonzero coefficient equal to
one. No threshold was used. The examples are calibration snapshots,
including dual and fitted SPIDERS configurations. They do not establish
which calibration is active in a live RTC.

- GPI2's 1509 × 11104 reconstructor has **one** zero coefficient in
  16,755,936 entries. Its tweeter selection and routing maps each have
  one unit coefficient per row. Its 2304-row expansion has 588 zero
  rows, 1412 unit rows and only 304 rows requiring a dot product.
- Classic's interaction matrix has 6319 nonzeros out of 79,712 entries
  (7.93%). Its stored reconstructor is completely dense. Its mirror
  expansion has 212 unit rows and 65 general rows. Copper's reconstructor
  has just three all-zero rows out of 253.
- SPIDERS dual SCC uses eight of ten output rows. Fitted exposure SCC
  has eight dense rows. Each CAL2 camera has four nonzero rows out of
  eight. That reduces the coefficient read from 32 to 16 MiB per
  application. The input still contains 1,048,576 values.

[The projection experiment](maps.jl) compares a prepared transposed
GEMV on the FITS array against a compact GEMV followed by an indexed
write of dense results, exact zeros and unit-row copies. Pure selection
needs no GEMV. Input and output vector lengths stay fixed. The four
mirror cases use two different finite input vectors. The reference
accumulates in Float64. This shortcut requires validated finite inputs.
For example, a dense zero times NaN can propagate NaN where a skipped
coefficient would hide it. A calibration replacement must rebuild the
row metadata and update any captured bindings.

The solve experiment uses the actual full-column-rank response D for
each of four SCC or LLOWFS calibrations. For measurement b and output
selection S the equations are

```text
D = Q R
R u = Qᵀ b
command = S u
```

The output selection happens **after** fitting every mode. Removing
unowned modes from D could couple their signal into the retained ones.
Factorization is outside the timer. The prepared solve stores the thin
Q and triangular R in Float32, executes a GEMV, solves the small coupled
system and applies the mask. CPU uses triangular division and GPU uses
one serial work item for eight or ten unknowns. No normal equations
are formed. The comparison covers one prepared solver design.


The reference uses Float64 Householder QR on the full response, tested
with two mixtures of all modes plus a deterministic residual. The
stored reconstruction matrix M was also checked on the full basis.

| Calibration | κ₂(D) | ‖M D − S‖ꜰ / ‖S‖ꜰ |
| --- | ---: | ---: |
| SPIDERS dual SCC | 8.98 | 4.56 × 10⁻⁷ |
| SPIDERS fitted SCC | 2.36 | 3.85 × 10⁻⁷ |
| CAL2 LLOWFS | 2.87 | 5.74 × 10⁻⁷ |
| CAL2 SCC | 69.61 | 2.43 × 10⁻⁶ |

### Paired matrix timings

Times are microseconds. Changes compare each alternative against dense
GEMV and give the number of faster paired blocks. Selection, routing
and expansion use the GPI2 tweeter. Classic uses its active-to-full
map. Dual and fitted denote SPIDERS SCC. The last two cases are CAL2.

| Backend | Map | Dense | Compact | QR solve | Compact change | Solve change |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| CPU | selection | 376.1618 | 0.7620 | — | -99.8% (6/6) | — |
| CPU | routing | 1161.7423 | 2.9105 | — | -99.7% (6/6) | — |
| CPU | expansion | 753.6208 | 29.9160 | — | -96.0% (6/6) | — |
| CPU | classic | 4.0575 | 1.4152 | — | -65.1% (6/6) | — |
| CPU | dual | 9.1975 | 6.3290 | 9.5497 | -31.2% (6/6) | +3.8% (0/6) |
| CPU | fitted | 6.2345 | — | 6.3845 | — | +2.4% (0/6) |
| CPU | llowfs | 2087.6530 | 1037.1565 | 2010.5685 | -50.3% (6/6) | -3.7% (5/6) |
| CPU | scc | 1808.2928 | 1027.0928 | 2027.7555 | -43.2% (6/6) | +12.1% (0/6) |
| CUDA | selection | 22.0113 | 7.9122 | — | -64.1% (6/6) | — |
| CUDA | routing | 38.6220 | 7.6940 | — | -80.1% (6/6) | — |
| CUDA | expansion | 27.5288 | 12.3255 | — | -55.2% (6/6) | — |
| CUDA | classic | 9.5730 | 10.2693 | — | +7.3% (0/6) | — |
| CUDA | dual | 10.6397 | 12.4132 | 16.6010 | +16.7% (0/6) | +56.0% (0/6) |
| CUDA | fitted | 11.0605 | — | 15.5140 | — | +40.3% (0/6) |
| CUDA | llowfs | 66.6048 | 40.4483 | 71.6342 | -39.3% (6/6) | +7.6% (0/6) |
| CUDA | scc | 67.3263 | 41.3725 | 72.8918 | -38.5% (6/6) | +8.3% (0/6) |
| AMDGPU | selection | 181.4200 | 16.0248 | — | -91.2% (6/6) | — |
| AMDGPU | routing | 457.0230 | 14.0662 | — | -96.9% (6/6) | — |
| AMDGPU | expansion | 269.4317 | 55.4790 | — | -79.4% (6/6) | — |
| AMDGPU | classic | 21.2698 | 18.3297 | — | -13.8% (6/6) | — |
| AMDGPU | dual | 40.8237 | 41.3623 | 48.9467 | +1.3% (2/6) | +19.9% (1/6) |
| AMDGPU | fitted | 40.3383 | — | 43.8143 | — | +8.6% (1/6) |
| AMDGPU | llowfs | 634.9513 | 367.0772 | 640.6065 | -42.2% (6/6) | +0.9% (1/6) |
| AMDGPU | scc | 699.2537 | 399.7985 | 706.0267 | -42.8% (6/6) | +1.0% (4/6) |

**Use a prepared product for these repeated fixed calibrations.** For
CAL2, compact storage won all 36 comparisons with the dense baseline
across two cameras and three backends. The prepared QR path reads all
eight basis columns and still needs a triangular solve. It lost to the
compact product on both cameras and every backend. For the smaller
SPIDERS dual case, compact execution helped on CPU, cost 16.7% on CUDA
and was close to even on AMDGPU. Selection should consider the cost
of the extra launch and the number of bytes omitted. GPI2's mixed
expansion rows merit checking against the existing GPU execution route.

[Command checks](maps-parity.csv) measured maximum relative errors of
9.72 × 10⁻⁶ for the stored products and 3.89 × 10⁻⁶ for prepared QR
against the Float64 references, rounded up. The smaller worst-case
QR error suggests testing higher precision when constructing the fixed
product if command accuracy is limiting. These inputs do not establish
a general accuracy advantage. All 2328 timed applications per backend
recorded zero host bytes and zero device allocation calls. Both GPU
runs used capture.

For a changing or rarely used operator, preparation and storage can
favor solving directly. Retain rank truncation or regularization when
required. Full-rank QR cannot replace a deliberately truncated SVD.
A matrix-free iterative solver would need an efficient forward and
adjoint operator, a convergence test on the scientific outputs, and
a bound on iterations and latency. The observed density of a fitted
reconstructor alone gives no such guarantee.

## Scope and reproduction

The experiments ran from the original AdaptiveOpticsSim.jl checkout,
local main `850d9a7574121222f5b1f16103972163adaf531f`. Existing REVIEW.md
edits and untracked FFT-pairs and propagation-traffic studies were left
alone. The neighboring adaptive-optics-simulations checkout was at
`63de4419a92e09246ae6fc34b3be38e4d4f11139` with local changes. Check the
artifact digests in the inventory when reproducing the projection tests.

The source paths under study are distinct.

- [AOS calibration](../../../../src/calibration/reconstructor_products.jl)
  delegates SVD construction to AdaptiveOpticsCalibration. Its covariance
  reconstructor in `src/tomography/covariance_reconstructor.jl` solves
  with Cholesky and falls back to LU in preparation. The
  [infinite-screen predictor](../../../../src/atmosphere/infinite_screen_math.jl)
  uses right division in preparation and matrix products at runtime.
  [Gaussian mirror models](../../../../src/optics/deformable_mirror.jl)
  already have separable and matrix-free execution. These cases give
  no reason to introduce per-frame matrix inversion.
- The generated CAL2 and SPIDERS graphs bind dense-vector reconstructors
  in the RTC. The GPI2 graph binds tweeter selection and projection there
  too. The installed FilterGraphAlgorithms 0.13.14 source already includes
  CPU row packing in `src/algorithms/wavefront_sensor/dense_vector_reconstruction.jl`
  and identity, selection and completion paths in
  `src/algorithms/deformable_mirror/cpu_projection.jl`. The CUDA extension
  also distinguishes projection structure. Timings compare isolated
  arithmetic with a plain GEMV baseline. They exclude input validation,
  calibration replacement and graph scheduling. Confirm the actual route
  before attributing any saving to an existing controller.

[The harness](measure.jl) times six blocks after warmup, reversing the
method order on alternate blocks. Tables report the median of block
medians. Each CSV stores individual nanosecond durations, captured
native graph node counts, Julia host bytes per block, device allocation
calls and the AMDGPU memory statistics refresh flag. Every GPU operation
is replayed as one captured graph with a blocking wait. CPU uses direct
calls. Input transfers, validation and plan construction are outside
the timer. CPU FFT blocks contain three calls at 512² and 1024², one
at 3072². GPU counts are 12 and four respectively. Map blocks contain
32 calls for mirrors and 12 for reconstruction. Other host workloads
were active. Small timing differences should be treated as inconclusive.

Julia 1.13.5 on Ryzen 7 6800H, RTX 3080 with CUDA.jl 6.6.0 and Radeon
680M with AMDGPU.jl 2.13.1 and local ROCm 7.2.1. The package requires
Julia 1.13 and excludes the 1.10 LTS. Use projects pointing to this AOS
checkout with KernelAbstractions 0.10.9, FITSIO 0.17.5, FFTW 1.10.0,
Statistics, SHA, LinearAlgebra and the respective GPU package. Enable
local ROCm in the AMD project's ROCm_Runtime preferences. CPU loads
neither GPU package. Run from the repository root with a fresh output
directory so the CPU references correspond to the same experiment.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
here=benchmarks/results/platform/2026-12-17-structured-operators
work=$(mktemp -d)
for test in fft maps; do
    for device in cpu cu amd; do
        project="$app"
        if [ "$device" = amd ]; then project="$amd_app"; fi
        julia --startup-file=no --compiled-modules=existing --project="$project" \
            "$here/$test.jl" "$device" "$work" ../adaptive-optics-simulations \
            > "$work/$test-$device.log"
    done
done
```

The lines starting with `parity,` contain the error columns in run order,
with flat, tilted and restored input for FFTs and two test inputs for
maps. The CPU `matrix,` lines contain the artifact inventory. The
`recovery,` lines give condition number and relative recovery error.
