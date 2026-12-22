# Backend Validation Guide

Status: active

## Purpose

Backend support is established per operation and exact target. A package load or
successful array allocation is not enough. Covered accelerator paths must run on
real hardware with scalar indexing disabled, preserve residency, and compare
against the declared CPU result.

## Paired calibration validation

The root, CPU, CUDA and AMDGPU test environments and the corresponding
benchmarks resolve AOC 0.18.8 or later in the 0.18 series from the
project registry. Update the registry before resolving these environments.

To test local edits to AOC, resolve both worktrees together in a separate
environment. Start from their common parent. Use separate Julia processes for
CPU and CUDA so backend loading matches the dedicated test environments.

```sh
env=$(mktemp -d)
julia --startup-file=no --project="$env" -e '
    using Pkg
    Pkg.develop([PackageSpec(path="AdaptiveOpticsCalibration"),
                 PackageSpec(path="AdaptiveOpticsSim.jl")])
    Pkg.add(["Aqua", "CUDA", "FFTW", "FixedSizeArrays", "KernelAbstractions",
             "SpecialFunctions", "Statistics", "SparseArrays"])
'
cd AdaptiveOpticsSim.jl
julia --startup-file=no --project="$env" test/runtests.jl quality core-optics calibration-workflows optics-ncpa
julia --startup-file=no --project="$env" test/cuda/operator_calibration.jl
```

The paired worktrees on `codex/matrix-free-calibration` started at AOS
`bcbbbd94` and public AOC `c46eddd`. They exclude existing simulator benchmark
and review edits. Julia 1.13.5, CUDA.jl 6.6.0 and KernelAbstractions 0.10.9
were used with an NVIDIA GeForce RTX 3080, driver 620.70.06. The CPU selectors
passed 1,388 checks. The CUDA operator selector passed 38 with device scalar
indexing disabled. This includes the returned device products of cold host
modal and KL solves.

The 16-by-16 pupil fixture introduces 25% excess gain along one normalized
influence column. Only that direction calibrates the residual. Tests compare
a different command plus sinusoidal noise and the response to noise alone
to an independently fitted dense inverse. Under zero-delay negative feedback
with gain 0.5, the OPD halves on each of six iterations. This checks sign,
command ordering and a controlled linear case. It does not establish stability
under delay, saturation or atmospheric disturbances. The 32-by-32 pupil test
checks the repeated modal eigenspace independently of eigenvector rotation.
The direct spectral quadrature fixture checks the FFT scale and wavelength.
See AOC's migration notes for the SPECULA application cross-checks.

### WP5 projected reconstruction

The clean public worktrees under `wp-calibration` on `codex/wp5-projected`
started at AOS `685ee6cc` and AOC `bbad2f9`. The seven WP5 source pins
selected AOC `1ccc8a2` for `ProjectedAction`. For local validation use the paired environment above.
The local pair excludes unrelated CAL2 results and private reconstructor edits.

On Julia 1.13.5 the four CPU selectors passed 1,434 checks. The CUDA
operator selector passed 54 checks on the RTX 3080 with CUDA.jl 6.6.0,
KernelAbstractions 0.10.9, driver 620.70.06 and scalar indexing disabled.
The 16×16 pupil fixture decodes four unequal signed command amplitudes,
removes a common measurement offset and rejects masked samples. A held-out
command and additive noise test the dense and factored predictions. After
one unit-gain physical subtraction the ordinary residual is zero to the
test tolerance. Folding leaves the OPD of the specified command component.
These checks use a linear, delay-free sensor and mirror.

Run `julia --startup-file=no --project="$env" benchmarks/projected_reconstruction.jl cuda`
from AOS with one Julia thread. This synthetic Float32 benchmark uses 512
measurements, 64 commands, diagonal unit variance, a constant nuisance
and one folded command. It compares a reused action workspace to one
precomputed dense folded matrix. The table shows microseconds per call
after 20 warmups, over 1,000 individual calls, synchronized on CUDA.
The CPU was a Ryzen 7 6800H with one BLAS thread.

| Device | Retained rank | Action median | Action p99 | Dense median | Dense p99 |
|---|---:|---:|---:|---:|---:|
| CPU | 8 | 0.270 | 0.281 | 1.072 | 1.392 |
| CPU | 64 | 1.302 | 1.352 | 1.072 | 1.112 |
| CUDA | 8 | 30.096 | 40.456 | 17.343 | 26.209 |
| CUDA | 64 | 29.986 | 40.115 | 17.283 | 24.025 |

Rank 8 and rank 64 required 18,944 and 147,968 bytes for factors and mask,
plus 2,080 and 2,304 scratch bytes respectively. The dense matrix occupied
131,072 bytes. Both CPU applications allocated zero host bytes in the warmed
sample. CUDA calls allocated 1,280 host bytes for the action and 560 for
dense multiplication, excluding synchronization. Device allocator traffic
was not measured. CPU preparation medians over 11 fits were 0.99 and
1.04 ms in the CPU run, excluding transfers. The lower rank saved storage
on both devices and time on CPU. Dense application was faster on this GPU
at both ranks. Choose using representative dimensions and retained rank.

#### Choosing a representation

Choose the retained rank from the optical error and noise requirements
first. For m measurements, n commands and rank r before folding, a dense
matrix has mn coefficients. The two factors have r(m + n). The corresponding
multiply counts cross at r = mn/(m + n), before masking and launch costs.

For Float32, the current factored path uses 4r(m + n) + m bytes including
the Boolean mask. One workspace adds 4(m + r) bytes. At 512 × 64 this saves
memory through rank 55 including scratch, or 56 for stored factors and mask
alone. Each concurrent application needs its own workspace.

A separate sweep used the same benchmark with ranks 1, 4, 8, 16, 24, 32,
36, 40, 44, 46, 48, 50, 52, 54, 56, 60 and 64. For each device, run
`compare(device, synchronize, r)` in ascending, descending and ascending
order. The following values are medians of the three run medians in µs.

| CPU rank | Factored | Dense |
|---|---:|---:|
| 8 | 0.280 | 1.092 |
| 32 | 0.732 | 1.092 |
| 44 | 0.942 | 1.092 |
| 48 | 1.042 | 1.102 |
| 50 | 1.132 | 1.092 |
| 52 | 1.092 | 1.102 |
| 54 | 1.203 | 1.102 |
| 64 | 1.312 | 1.112 |

On this CPU, factored won at every sampled rank through 48. Results at
52 varied by run. Dense won at 50 and all sampled ranks from 54 onward.
On the RTX 3080, dense was faster at every sampled rank, including one.
Recheck the crossover for other dimensions, batching or device backends.

### WP6 matrix-free tomography

The clean `wp-calibration/AdaptiveOpticsSim.jl` and
`wp-calibration/AdaptiveOpticsCalibration` worktrees on
`codex/wp6-tomography` started at public AOS `3cd97968` and AOC `1ccc8a2`.
WP6 was validated against AOC `6bff1ea`. AOS 0.4.7 uses the same solver
from the registered AOC 0.18.3 release. To reproduce the paired development
checks, set up the environment above.
Run these commands from AOS with one Julia and one BLAS thread.

```sh
julia --startup-file=no --project="$env" test/runtests.jl quality tomography
julia --startup-file=no --project="$env" test/cuda/iterative_tomography.jl
julia --startup-file=no --project="$env" benchmarks/matrix_free_tomography.jl cuda
```

Julia 1.13.5 passed 265 CPU checks including Aqua and 18 CUDA checks
with scalar indexing disabled. The two-guide fixture uses two layers,
registered pupils, four finite-height fit sources, a held-out phase and
additive slope noise. The measured projection test uses frozen
covariances from AOS `21ebf111d9b9b3ff37531cf67a7c8deaf19d62a5`.
The model projection checks sparse storage, signal-relative noise and
the wavelength conversion.

The following Float64 model results use the same physical parameters and
fully illuminated 2×2 or 4×4 lenslets per guide. The input is sin(i/3)
in simulation order, tolerance 10⁻⁸ and limit 160 iterations. Relative
error compares the fit with a dense CPU reconstruction. Medians cover
five preparations, eleven solves and 101 stored inverse applications
after warmup. Device timings include synchronization. The CPU was a
Ryzen 7 6800H. CUDA.jl 6.6.0 and KernelAbstractions 0.10.9 ran on an
RTX 3080 with driver 620.70.06.

| Device | Guide samples | Measurements | Iterations | True residual | Relative fit error | Prepare (ms) | Solve (ms) | Dense apply (µs) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CPU | 50 | 16 | 17 | 2.54e-9 | 6.51e-9 | 0.627 | 29.84 | 0.090 |
| CUDA | 50 | 16 | 17 | 3.17e-9 | 1.36e-8 | 0.761 | 7.76 | 23.18 |
| CPU | 162 | 64 | 43 | 1.79e-9 | 1.57e-9 | 2.369 | 698.95 | 0.461 |
| CUDA | 162 | 64 | 41 | 9.49e-9 | 1.69e-8 | 2.497 | 71.21 | 17.05 |

| Guide samples | CPU plan (B) | CUDA plan (B) | Scratch (B) | Dense Cxx + averaged Cox (B) | Stored inverse (B) |
|---|---:|---:|---:|---:|---:|
| 50 | 7,816 | 6,900 | 2,440 | 30,000 | 3,200 |
| 162 | 27,144 | 23,796 | 8,392 | 314,928 | 41,472 |

The plan totals count array payloads, including sparse indices. Scratch
covers one solve. These figures exclude allocator overhead, inputs,
output and temporary library storage. Julia host allocations per warmed
solve were 48 bytes on CPU and 122,752 or 275,040 bytes for CUDA calls.
Device allocator traffic was not measured. Dense CPU setup took about
4.6 and 46.9 ms respectively. The stored inverse was faster to apply
in both cases. Consider the iterative path when covariance storage limits
setup and the workload tolerates repeated evaluations. Recheck convergence
and cost for each geometry, precision and noise model.

### WP7–12 bounded calibration

The paired `codex/wp7-12` worktrees started clean at public AOC
`ec5f521380f030f645765c19a0bce4ce40f04514` and AOS
`5f19707739cf3415e1dec69c7ca30e34cfce6c8d`. AOS 0.4.8 requires
AOC 0.18.4 or later in the 0.18 series. To reproduce the development
checks, use the paired environment above and run from AOS with one Julia
and one BLAS thread.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export POCL_CACHE_DIR="$env/pocl"
mkdir -p "$POCL_CACHE_DIR"
julia --startup-file=no --project="$env" test/runtests.jl ka-cpu tomography quality core-optics calibration-workflows wfs-lift
julia --startup-file=no --project="$env" -e '
    include("test/cuda/iterative_tomography.jl")
    include("test/cuda/operator_calibration.jl")
    include("test/matrix_free_lift.jl")
    MatrixFreeLiFTTests.exercise(CUDA.CuArray, AdaptiveOpticsSim.Backends.CUDABackend())
'
julia --startup-file=no --project="$env" benchmarks/bounded_calibration.jl cuda
```

Julia 1.13.5 passed 3,272 checks in these CPU suites and 114 in the
focused CUDA tests with scalar indexing disabled. One CPU run encountered
a PoCL program creation error during detector compilation. The complete
selection passed on rerun with its own cache as shown above. AOC's `MIGRATION.md`
records the independent SPECULA comparisons and their limits.

The Float64 medians below cover three preparations and seven warmed
applications. Device timings include synchronization. The host was a
Ryzen 7 6800H. CUDA.jl 6.6.0 and KernelAbstractions 0.10.9 ran on an
RTX 3080 with driver 620.70.06. The final column measures Julia host
allocation during one application. Device allocator traffic was unmeasured.

| Operation | CPU setup (µs) | CUDA setup (µs) | CPU apply (µs) | CUDA apply (µs) | CPU / CUDA host bytes |
|---|---:|---:|---:|---:|---:|
| WP7 masked mirror fit | 1.01 | 29.2 | 1,381 | 8,168 | 0 / 43,072 |
| WP8 signed decoding | 0.17 | 10.5 | 256 | 577 | 67,896 / 28,432 |
| WP9 partial KL and synthesis | 35,287 | 157,463 | 24.9 | 155 | 0 / 6,240 |
| WP10 direct covariance | 2,406 | 2,676 | 734,950 | 70,869 | 48 / 281,568 |
| WP10 tabulated covariance | 3,725 | 4,025 | 350,742 | 37,066 | 48 / 392,080 |
| WP11 weighted LiFT step | 39.5 | 214 | 662 | 2,797 | 96 / 67,728 |
| WP12 corrected influence | 87.7 | 574 | 24.1 | 105 | 0 / 4,480 |

Storage figures count selected array payloads in bytes. They exclude
allocator overhead, input and output, borrowed models, library temporaries
and setup scratch. They cannot establish peak memory or a crossover size.

* **WP7.** A 448×16 mirror takes 3,840 bytes of geometry and 7,552
  bytes of solver scratch. The sampled map and its inverse take 114,688
  bytes. Seven iterations matched dense least squares within 3.12 × 10⁻¹¹
  relative error. Tests check masked row order, adjoint products and
  signed commands for three slope layouts.
* **WP8.** For 31 commands, 256 measurements and 64 exposures the plan
  holds 744 bytes. Two response vectors take 4,096 bytes compared with
  131,072 for replay. Both methods return the full 256×31 derivative.
  Timing includes synthetic data generation. Separate optical tests
  interrupt a signed pair and check restoration.
* **WP9.** On a 16×16 pupil with 16 actuators and six starting columns,
  two modes converged in 34 iterations. The fraction of synthesized
  field norm outside the dense subspace was below 9.13 × 10⁻⁵. Keep 256
  bytes of commands and 2,176 bytes of synthesis scratch. Retaining
  sampled modes with commands would take 4,352 bytes. The small Ritz
  problems run on CPU. Leading-mode coverage depends on the starting block.
* **WP10.** Use the 162-sample, 64-slope case above. Adding 4,097 radial
  values and their scale costs 32,784 bytes. Solver scratch stays at
  8,392 bytes. Iteration counts rose from 43 to 57 on CPU and 42 to 56
  on CUDA. All direct relative residuals were below 7.34 × 10⁻⁹ at
  tolerance 10⁻⁸. The stored inverse still applies faster.
* **WP11.** Two of three modes on a 16×16 image use 4,136 bytes of
  plan arrays and 8,240 bytes of vector scratch including one 2,048-byte
  column. This excludes physical propagation workspace. Two explicit
  Jacobians alone take 8,192 bytes. With few modes, regenerating columns
  can cost time without saving memory. Tests compare a physical
  perturbation and a weighted dense step in both precisions.
* **WP12.** A 256×16 analytic mirror with a gain error on the first
  actuator used three calibration probes and a rank-one correction.
  The factors take 2,176 bytes and scratch takes 2,056 bytes. A sampled
  map takes 32,768 bytes. Select rank using independent commands and
  noise tests for the intended optics.

### WP13–18 streaming and directional methods

Development started from clean `codex/wp13-18` worktrees under
`wp-calibration` at public AOC `f0ac9dd9de293235a28e1e3656ec2943908c5c25`
and AOS `404d96790a8fd2bfbfd57095031ae846ede6c4ba`. AOS 0.4.9 requires
AOC 0.18.5 or a later 0.18.x release. To reproduce the paired validation,
use the environment above. Repeat the WP7–12 CPU and CUDA test commands
above and run the following benchmark from AOS, with the same thread
settings and PoCL cache.

```sh
julia --startup-file=no --project="$env" benchmarks/operator_fits.jl cuda
```

The test host ran Julia 1.13.5 on a Ryzen 7 6800H and a GeForce RTX 3080
with CUDA.jl 6.6.0, driver 620.70.06, KernelAbstractions 0.10.9 and
FFTW.jl 1.10.0. CUDA scalar indexing was disabled. The six CPU
suites passed 3,340 checks and the three focused CUDA groups passed 178.
After adding the full-grid and dark-hole tests, the optical group passed
76 checks per backend in isolated Julia processes, including 20 new
checks per backend. The group covers both Float32 and Float64, full
binned and cropped unbinned grids, real adjoints, field differences and
rejection of object blur. AOC's `MIGRATION.md` records the independent
SPECULA results, input mappings and reference limits.

The table gives warmed Float64 medians in microseconds with one Julia
thread and one BLAS thread. Each row uses three plan preparations and
seven applications. CUDA samples include synchronization. Applications
reuse numerical workspaces where supported. Host bytes are Julia
allocations for one warmed application. They exclude device allocations.

| Case | CPU setup | CPU apply | CUDA setup | CUDA apply | Host bytes CPU / CUDA |
|---|---:|---:|---:|---:|---:|
| WP13 batch | 0.02 | 152 | 0.42 | 976 | 351,240 / 37,056 |
| WP13 streamed pairs | 11.3 | 154 | 612 | 843 | 58,784 / 57,120 |
| WP14 direct | 2,312 | 651,505 | 2,466 | 70,091 | 48 / 275,056 |
| WP14 FFT | 5,425 | 48,676 | 5,610 | 24,213 | 2,608 / 675,824 |
| WP14 FFT, four-row blocks | 16,082 | 49,380 | 16,344 | 28,146 | 3,376 / 918,944 |
| WP15 weighted fit | 0.49 | 1,055 | 68.0 | 6,104 | 0 / 149,120 |
| WP16 LiFT columns | 37.1 | 600 | 527 | 2,595 | 96 / 67,728 |
| WP16 directional LiFT | 41.0 | 29.6 | 548 | 990 | 1,200 / 51,088 |
| WP16 directional EFC | 44.5 | 44.5 | 289 | 945 | 256 / 51,776 |
| WP17 registration QR | 0.02 | 101 | 0.79 | 1,615 | 24,248 / 70,832 |

Array payloads below exclude library work areas, memory pools and plan
metadata. Scalar reductions can synchronize GPU execution. The toy sizes
illustrate trade-offs for these workloads only.

* **WP13.** A 1,024×32 response history occupies 262,144 bytes. The rank-four
  stream uses three columns (24,576 bytes), 33,792 bytes of output factors
  and 10,240 bytes of probes and weights. The benchmark replays a common
  fixture and excludes physical acquisition. The stream moves the probe
  SVD into setup. Batch repeats it each cycle.
* **WP14.** Two aligned guides, two layers and four lenslets across the
  pupil give 64 measurements. The host prepares 75,280 bytes of spectrum
  and indices for placement on the target device. FFT buffers add 73,984
  bytes. Four-row blocks add 2,048 bytes of values plus sparse indices.
  Direct, FFT and blocked FFT used 40, 40 and 52 iterations on CPU and
  41, 44 and 56 on CUDA. Direct relative residuals stayed below 10⁻⁸
  and relative differences from the direct estimate below 1.6 × 10⁻⁸.
  Blocking increased setup time and iterations on this ordering.
* **WP15.** The 256×16 mirror fit took 21 iterations with relative normal
  residual below 1.4 × 10⁻⁹ and 8,704 bytes of vector scratch. A prepared
  32,768-byte dense inverse applied in 0.36 µs on CPU and 20.9 µs on CUDA.
  Its construction was excluded. For this small repeated fit dense wins.
* **WP16.** Two selected modes on a 16×16 pupil took two iterations for
  both LiFT methods and EFC. Relative normal residuals were below 3 × 10⁻¹⁶.
  Creating LiFT scratch for columns versus directional products took 12.1
  versus 17.8 µs on CPU and 322 versus 91.4 µs on CUDA. EFC used a
  16,384-byte FFT buffer plus propagation and solve scratch. The corresponding
  two-column field Jacobian would occupy 32,768 bytes. The initial uniform
  zero-field target exhausted the iteration budget. Pure pupil phase
  perturbations conserve power on a complete FFT grid, leaving a vanishing
  gradient. The measured case uses a one-sided 14×7 dark hole with the
  same 10⁻⁸ tolerance. Tests check the power derivative and a masked dense
  least-squares solution.
* **WP17.** Sixteen blocks of 256 rows recovered rank three. A single
  8,320-byte QR stack replaces 131,072 bytes of augmented responses.
  The benchmark replays the full fixture, excluding optical acquisition.
  CUDA transfers the final 4×4 factor to the host for TSVD. A direct
  host least-squares solve on the full fixture took 32.5 µs in the CPU run.
* **WP18.** For the same 256×16 mirror, 21 warmed products and five
  materializations supplied costs. The existing analytic map needed zero
  additional retained bytes and took 23.2 µs on CPU and 39.9 µs on CUDA.
  The sampled matrix added 32,768 bytes, cost 17.6 and 12.0 µs to build
  and took 0.32 and 17.2 µs per product. With that incremental budget
  and a 10⁻⁸ error limit both devices chose dense for one and 1,000 uses.
  Relative discrepancies on the probe were below 2.2 × 10⁻¹⁶. Use
  representative held-out probes and include peak storage when choosing
  a representation for another workload.

### WP19–24 modal, gain and tomography operators

The clean public worktrees under `wp-calibration` started at AOC
`f33a6d8bf487a82a80ad821cd1e25b9fe668be4d` and AOS
`7df3563a558b86adfdd5f28f446f4623b8a726fe` on `codex/wp19-24`. The
private checkout was excluded. AOS 0.4.10 requires AOC 0.18.6 or a later
0.18.x release. Use the paired environment above to reproduce these checks.

Validation ran on `rtc` with Linux x86-64, Ryzen 9 9950X3D, GeForce
RTX 3080 (10 GiB), Julia 1.13.5, CUDA.jl 6.6.0, CUDA runtime 13.5.0,
driver 620.70.10 and KernelAbstractions 0.10.9. The environment included
the test dependencies in both projects. Set `JULIA_NUM_THREADS`,
`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS` and `MKL_NUM_THREADS` to one.
Use a disposable PoCL cache. Run these from AOS with `env` and `aoc`
set to absolute paths.

```sh
julia --startup-file=no --project="$env" test/runtests.jl quality tomography calibration-workflows wfs-lift core-optics ka-cpu
julia --startup-file=no --project="$env" -e '
    import CUDA, AdaptiveOpticsSim as S
    CUDA.allowscalar(false)
    include("test/iterative_tomography.jl")
    include("test/operator_calibration.jl")
    include("test/matrix_free_lift.jl")
    gpu = S.Calibration.GPUArrayBuildBackend(S.Backends.CUDABackendTag)
    for (array, backend, build) in ((Array, S.Backends.CPUBackend(), S.Calibration.NativeBuildBackend()),
                                    (CUDA.CuArray, S.Backends.CUDABackend(), gpu))
        OperatorCalibrationTests.exercise(array, backend)
        MatrixFreeLiFTTests.exercise(array, backend)
        IterativeTomographyTests.exercise(array, build)
    end'
for suite in operators tomography gain; do
    julia --startup-file=no --project="$env" "$aoc/test/cuda/runtests.jl" "$suite"
done
julia --startup-file=no --project="$env" "$aoc/benchmark/operator_storage.jl" cuda
julia --startup-file=no --project="$env" benchmarks/physical_operators.jl cuda
```

The six AOS CPU selectors passed 3,453 checks, including Aqua and both
Zernike kernel directions on KA CPU. After adding the pupil mismatch guard
and direct sampled comparisons, the three focused files passed 312 checks
on each device. These counts overlap. AOC passed 5,973 CPU checks in
`Pkg.test()`, the Documenter build and 1,353 CUDA checks with scalar
indexing disabled. See AOC `MIGRATION.md` for SPECULA input mappings,
direct equations and comparison limits. No graph capture, AMDGPU or
hard real-time qualification was performed.

The measurements use warmed medians in µs over three setups and seven synchronized
applications per variant. The CPU run used logical CPU 10. Each benchmark
checks numerical agreement outside the timed loop. CPU host allocation
counters ranged from 0 to 16,560 bytes per call. The following byte counts
describe explicit array payloads. They exclude the Julia runtime, FFT plans,
vendor-library work areas, memory pools and benchmark inputs. They give
scoped storage estimates. Total process or GPU peaks were not measured.

* **WP19.** The existing 256×16 influence response is borrowed. A 16×8
  Float64 command transform occupies 1,024 bytes. Its action uses 2,176
  bytes of scratch and avoids a 16,384-byte sampled basis. The sampled
  product was faster on CPU. Tests propagate partial KL modes and compare
  both real adjoints and complex fields on sampled and factored optics.
* **WP20.** For sixteen actuators and rank four, array storage for commands
  and factors fell from 5,632 to 192 bytes. The streamed fit used 6,304
  bytes of vector scratch with generated commands and 6,144 with explicit
  commands. Both read the same response replay. The 16 amplitudes transfer
  to the host for sorting at setup. Four indices and four inverse energies
  return to the device. The shared response fixture and final correction
  factors are excluded.
* **WP21.** A 32×32 pupil with 16 modes requires 131,072 sampled bytes.
  The analytic map retained 17,152 bytes, rising to 49,920 with four cached
  columns or 148,224 with all columns. Setup reads the pupil on the host
  and uploads coordinates, normalization, orders and selected samples.
  A fully cached analytic map duplicates metadata. Prefer a sampled
  matrix when every column will be stored and applied repeatedly.
* **WP22.** Two aligned guides and two fit directions at the same slant
  height use 16 slopes and four actuator outputs. All variants include
  the FFT guide solve, direct PCG acceptance and mirror fit. The fused
  action eliminates 800 bytes of cross scratch. The FFT fit uses 22,032
  additional bytes for the weighted spectrum and indices while reusing
  the solve buffers. The 512-byte dense command map takes 16 impulse
  solves to construct. Its setup time is incremental to the fused plan.
  Check held-out slopes because stopping depends on the input. PCG
  and iterative fitting use host scalar reductions.
* **WP23.** A two-column real block takes 4,096 bytes on the 16×16 grid.
  The eight real spectra require 16,384 bytes when fully cached, half the
  complex reference. The two-column cache consumes 4,096 bytes. Each call normalizes the current frame and computes complex
  sensitivity ratios. Only scalar reductions require host results.
* **WP24.** Eight of sixteen orthogonal command directions are retained
  for 256 measurements. The 17,664-byte factors and validity mask need
  2,112 bytes of apply scratch. The benchmark supplies the known scale
  √128 and tests an independent in-span vector plus a constant nuisance.
  The response is applied column by column on its device. Thin SVDs,
  whitening and nuisance removal use backend arrays. Rank, scale and
  adjoint coupling are scalar diagnostics. This trial does not establish
  accuracy for commands outside the span.

The CUDA columns give the range of two warmed medians with normal CPU
affinity, after one complete run of both benchmark functions in the same
Julia process. GPU process samples immediately before and after each run
showed only that Julia process. An earlier run pinned to one logical CPU
had roughly 8 ms delays even for a tiny dense product. The modal timing
remained variable on the shared host. These are workload examples.
The cause of the delays was not isolated.

| Float64 case | CPU setup | CPU apply | CUDA setup | CUDA apply |
| --- | ---: | ---: | ---: | ---: |
| Modal synthesis | 0.02 | 0.28 | 0.21–101 | 58–1,769 |
| Sampled modal | 0.97 | 0.11 | 13–14 | 10.2 |
| Explicit probes | 27.7 | 20.5 | 731–743 | 524–531 |
| Generated probes | 0.35 | 22.0 | 33.2–33.4 | 1,311–1,623 |
| Sampled Zernike | 375 | 0.76 | 399–764 | 9.77–12.0 |
| Analytic Zernike | 123 | 88.7 | 136–234 | 70.6–73.0 |
| Four cached modes | 123 | 72.5 | 142–248 | 61.5–63.5 |
| Sixteen cached modes | 130 | 18.3 | 152–300 | 9.74–11.3 |
| Direct fit prediction | 1,576 | 3,443 | 1,690–1,692 | 3,667–3,673 |
| Fused fit prediction | 1,581 | 3,411 | 1,700–2,403 | 4,309–4,391 |
| FFT fit prediction | 3,874 | 1,270 | 3,954–4,017 | 3,422–3,462 |
| Materialized commands | 54,799 | 0.05 | 71,225–71,265 | 16.3–19.0 |
| No cached gain spectra | 13.8 | 6.76 | 765–773 | 752–753 |
| Two cached spectra | 14.4 | 5.52 | 759–767 | 599–606 |
| Eight cached spectra | 14.7 | 1.87 | 772–789 | 183–188 |
| Trial inverse | 33.0 | 0.24 | 1,256–1,278 | 24.9 |

The held-out command map differed from direct prediction by 1.82 × 10⁻⁹
on CPU and 1.22 × 10⁻⁹ on CUDA in relative 2-norm. The maximum accepted
PCG residual was below 10⁻⁹. Other measured product differences were below
6 × 10⁻¹⁴. The projected trial retained rank eight with relative adjoint
coupling below 5 × 10⁻¹⁷. Repeat on the intended grid and hardware before
choosing a cache size or paying for materialization.

## Test Selection

Tests are registered in `test/test_selection.jl`.

~~~bash
julia --project=. test/ci/run_selected_tests.jl algorithm-graphs
julia --project=. test/ci/run_selected_tests.jl core
julia --project=. test/ci/run_selected_tests.jl sensors
julia --project=. test/ci/run_selected_tests.jl backends
julia --project=. test/ci/run_selected_tests.jl ka-cpu
julia --threads=4 --project=. test/ci/run_selected_tests.jl grouped-cpu
~~~

The manual `grouped-cpu` job runs the same selector as the local planner.
It exercises the grouped stack kernels in `ka-cpu` and grouped stream
execution in `algorithm-graphs` with four Julia threads.

The CPU `algorithm-graphs` suite and the shared GPU runner compare Fresnel
fields, Fraunhofer fields and focal intensity with
[HCIPy and SPECULA outputs](../test/reference_propagation/README.md).
The [physical replay](../test/physical_replay.jl) checks a moving three-layer
atmosphere, scintillation, unwrapped OPD and absolute sensor rates. Direct
Fourier sums and pixel integrals provide independent sensor references.
The same fixture runs on CPU and in captured accelerator graphs.
The older `test/reference_data_specula` bundle preserves AOS outputs from
scenarios based on SPECULA contracts. Use it to detect changes in AOS.

Bare `Pkg.test()` is the full local CPU composition gate:

~~~bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1   julia --project=. --startup-file=no -e 'using Pkg; Pkg.test()'
~~~

Use the impact planner to see the repository policy for changed paths:

~~~bash
julia --project=. test/ci/impact_planner.jl --path path/to/changed_file.jl
~~~

## CPU Matrix

`ka-cpu` exercises KernelAbstractions CPU kernels and style constraints.
`backend-smoke` exercises an optional backend only when its package was imported
before `AdaptiveOpticsSim` loaded and its device is functional. The dedicated
AMDGPU and CUDA entry points preload their backends so extensions are available
when the shared harness loads. Skipped CPU smoke tests leave hardware
qualification to these dedicated runs.

Set Julia, BLAS, FFT-provider, OpenMP, and vendor math-library thread counts
deliberately. Deterministic evidence uses one thread. Performance evidence must
record the complete thread configuration and avoid nested oversubscription.

Use CUDA for GPU performance benchmarks, profiling and tuning. Use AMDGPU
to verify portability of the same algorithms and execution contracts.
Check numerical correctness, device residency, type stability, capture
where required, and steady-state allocations on both backends.

Compiled optical paths batch independent fast-path/anchor fields over the third
array axis; FFTs transform only canonical `(y,x)` axes `(1,2)`. Frozen filter
transfers use corner ordering internally. Fused packing retains centred input,
padding and cropping semantics; unpacking applies the frozen phase. The two branches reuse
one image batch and one optional defocus batch in stream order.

Cold preparation may select measured backend-specific lowering without changing
YAML topology or optical coefficients. The CUDA 512² ComplexF32 path on sm86
with 5 MiB L2 retains an exactly verified real, even edge multiplier as a
quarter-sized indexed view. It adds 266,244 bytes per owner while preserving the
original complex array for the ordinary numerical executor. Complex, asymmetric
or multiple distinct edges retain their original storage. CPU, AMDGPU, other
grids/precisions and unqualified CUDA devices retain the existing policy.

For the same CUDA class, default math mode selects cuBLAS `Cgemm3m` for cubic
512² products. This Gaussian complex algorithm uses three full-precision real
products and changes rounding; it does not enable TF32 or reduce input precision.
Smaller/rectangular products and explicit non-default math modes keep ordinary
GEMM. The retained `prepared=false` executor always uses the original coefficients
and GEMM selection. Compare changed inputs and reset against that executor at
the fitted model's existing accuracy limit before claiming a performance gain.
Shared FFT/field/checkpoint storage remains serialized; concurrent replay of an
owner is unsupported. Reprepare and recapture after changing fixed configuration
or the execution policy. Live DM/pupil inputs remain bound and can change.

The same qualified CUDA class groups four independent 221² image resamplings.
Crop and inverse centering share one pack pass; FFTs transform only `(y,x)`.
A column-permuted copy of the fixed resampling matrix accepts raw FFT order,
then two ordinary FP32 strided-batched GEMMs produce the original source slots.
The dot-product summation order changes, so validate complex fields/intensities
against the retained ordinary executor. A final partial group zeros unused
planes before execution and writes only valid outputs. Prefix/checkpoint order
is unchanged and the batch is drained before source products are consumed.
Two field stacks plus the reordered matrix add 3,516,552 bytes per owner,
excluding FFT/library work areas. Other backends and unqualified shapes retain
per-source execution. Prepared physical resampling also omits exactly verified
identity rolls and fuses division followed by the existing post multiplier.
Terminal paired paths with prepared image batching perform that division and
post multiplication while packing the image crop, avoiding full-field
finalization. Checkpoint and ordinary resampling paths retain finalized fields.
This adds no buffers; the next plane/path overwrites or restores raw scratch
before consuming it. Fused GPU complex multiplication can change contraction
roundoff, so retain original-device comparisons at the existing accuracy gates.

The same CUDA class and default math mode can pair independent closed/only
physical propagation suffixes in two 512² planes. Preparation requires equal
geometry, shared-prefix reuse counts and checkpoint cuts, disjoint checkpoint
outputs and no dependency on a current sibling producer. Unsupported operation
sequences retain serial execution. Shared prefixes execute once, roots finish
in their original order, and each checkpoint retains its original buffer.
Private PROPER kernels reuse common phase factors while preserving the scalar
multiplier order; FFTs transform axes `(1,2)` only. The two-plane field adds
4,194,304 bytes per owner, excluding FFT work areas. Existing scalar mapping
scratch consumes terminal planes in order. Other backend policies remain
unchanged; focused CPU/CUDA/AMDGPU tests force the portable numerical path and
compare complex fields, checkpoints and intensities, including zero fields,
changed inputs, poisoned scratch and replay. This optimization changes execution
prepared from YAML, not its topology or scientific coefficients.

Prepared scalar groups also admit six/ten-transform stencils, bounded by the
next checkpoint. The first sampled multiplier can execute in the existing pack,
which reads a retained prefix input directly. Multiplier order, checkpoint buffers
and terminal PTP/resampling cancellation are preserved. This adds no field or
coefficient storage. Propagation tuple construction narrows the preparation-time
common type before submission; captured replay retains the same ownership rules.

On SM 8.6 with 5 MiB of L2 and default CUDA math, scalar ComplexF32
trains can join mapping passes around their original FFTs. The 480² and
1024² grids cache fixed phases and sampled multipliers. The 3072² and
4096² grids retain the two axes of each quadratic phase after checking
their product against the full PROPER table. They apply the ordinary
optics at the original input geometry of each surface. A failed factor
check or a cache over 128 MiB selects ordinary propagation. Other device
classes retain ordinary execution.

The shared prefix uses the same policy as a complete train. Each branch
resumes at the fork with its own FFT scratch and only the remaining
steps. Runtime OPD keeps its original interpolation and phase arithmetic.
Changes to fixed optics require new preparation and capture. See the
[camera measurements](../benchmarks/results/platform/2026-12-14-camera-propagation/README.md)
for the sampling and memory tradeoffs.

External-pupil GPU exposure helpers capture validation, accumulation, finish,
clear and detector scaling separately. Float64 scientific accumulation and
callback/error ordering are retained. All active optical outputs pass validation
before exposure integration starts. With read-only sampling queries, a shared
propagation can reuse those checks until the first emission. For independently
stepped graphs, only the final active output qualifies, since a later optical
node can change an earlier product. After an emission, the next integration
checks intensity and detector-rate range again, including the remainder of a
sample that crosses an exposure boundary. Each replay acquires bound arrays through
the backend's public stream-ownership protocol, including callback writes from
another stream. Chopped variants share scientific exposure storage under the
existing serialized-owner contract. CPU and unsupported representations retain
ordinary helpers. Compare against the original device executor for exact
exposure arithmetic; cross-backend division can differ in the last bit.

Run `julia --project=test/proper test/proper/compiled_paths.jl` for the focused
CPU equations and warmed zero-allocation checks. The CUDA/AMDGPU compiled-path
selectors exercise the same odd/even, mixed-defocus and ghost fixtures with
streamed execution, capture replay, changed live inputs and reset. A captured
compiled optical node stages its six validation flags on the replay stream
before the graph completion wait. Completion checks the staged flags before
publishing the step. The private
qualification hook `_enqueue_compiled_paths!(owner, share_prefix, batch_fast)`
can select the original per-plane filters with `batch_fast=false`; this is not
an instrument setting. Compare all products and individual envelopes before
timing the exact fitted model. Record both model-step latency and retained
storage: the 221-square, 39-plane image batch and 285-square, 21-plane defocus
batch add 57,768,384 bytes of Float32 complex fields/transfers (55.09 MiB),
excluding FFT-provider work areas. Float64 doubles that payload. CPU checks do
not establish accelerator capture support or deadline performance.

## AMDGPU

The maintained local ROCm target is:

~~~bash
julia --project=test/amdgpu --startup-file=no   -e 'using Pkg; Pkg.instantiate()'
julia --project=test/amdgpu --startup-file=no test/runtests_amdgpu.jl
~~~

For detector-only changes:

~~~bash
julia --project=test/amdgpu --startup-file=no test/runtests_amdgpu_detectors.jl
~~~

AMDGPU validation must record the Julia, AMDGPU, ROCm, kernel/driver, and device
versions. Run with scalar indexing disabled. Check output values, exact device
identity, and public completion behavior.

The hardware target also records the qualified regular-grid DM and pupil-OPD
composition sequence as one HIP Graph, changes the retained command buffer
between replays, and verifies the composed output. A separate captured
multilayer-atmosphere graph is compared frame by frame with stream execution;
the test verifies evolving turbulence, host epoch publication, and reset
reproducibility. Shack-Hartmann and both maintained Pyramid modulation paths
are compared with stream execution. The CCD, global-shutter CMOS, and
linear-mode EMCCD fixtures also verify stochastic evolution, stream parity,
ADC output, and reset replay. The target separately captures the
device-resident SplitMix64 normal and Poisson paths, verifies that replay
advances both streams, and verifies RNG reset reproducibility. This is required
evidence for `CapturedGraphExecution`; a standalone HIP Graph smoke test is not
sufficient.

The target also executes a two-lane `GroupedStreamGraphExecution` fixture. It
must retain distinct streams, honor the device-event barrier before both
dependent modal expansions, match the single-stream numerical result after
changed inputs, and remain reproducible after reset.

## Local CUDA

Run the CUDA target on the local CUDA host:

~~~bash
julia --project=test/cuda --startup-file=no -e "using Pkg; Pkg.instantiate()"
julia --project=test/cuda --startup-file=no test/runtests_cuda.jl
~~~

For detector-only changes, use `test/runtests_cuda_detectors.jl`. Record Julia,
CUDA.jl, toolkit, driver, and GPU versions. CUDA is manually validated but is
not a continuously available release gate.

The following checks run separately from `test/runtests_cuda.jl`. Choose
the script for the operation under review and start a fresh Julia process
for each. For the two scripts that take a backend argument, use the AMDGPU
project and `amdgpu` on that hardware.

~~~bash
julia --startup-file=no --project=test/cuda test/cuda_spectral_synthesis.jl
julia --startup-file=no --project=test/cuda test/cuda_second_order_response.jl
julia --startup-file=no --project=test/cuda test/test_detector_frame_layout_gpu.jl cuda
julia --startup-file=no --project=test/cuda test/spatial_ao_residual_gpu.jl cuda
~~~

For pyramid modulation, `modulation_batch_policy.jl` checks the default
policy. `modulation_batches.jl` overrides batch selection. `fft_layout.jl`
forces the transposed FFT and includes the storage checks under that
override. Run `modulation_storage.jl` separately for the default layout.

~~~bash
for check in modulation_batch_policy modulation_batches separable_modulation modulation_storage fft_layout
do
    julia --startup-file=no --project=test/cuda "test/cuda/$check.jl" || exit 1
done
~~~

The CUDA test and benchmark projects use compatibility ranges. On Julia 1.13.4,
CUDA.jl 6.6.0, KernelAbstractions 0.10.9, and AdaptiveOpticsCalibration 0.17.7,
the RTX 3080 passed all 2,280 assertions, including the warmed snapshot
allocation check. The runtime review includes both resolved manifests and the
standalone allocation benchmark. [CUDA snapshot results and reproduction](../benchmarks/results/platform/2026-12-08-runtime-review/README.md#warmed-cuda-snapshot-allocation)

The CUDA and AMDGPU targets compare grouped execution with serial execution
on a graph with group widths `(2,1,2)`. They check distinct streams, changed
inputs, publication of a delayed link from the final secondary lane, and reset.

For the 352-square Shack-Hartmann pupil workgroup comparison:

~~~bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AOS_SH_RESULTS=/tmp/sh-workgroups.toml \
  julia --startup-file=no --project=test/cuda \
  benchmarks/benchmark_sh_pupil_workgroups_cuda.jl cuda
~~~

The benchmark specializes only its process's pupil launcher. It compares CUDA
event batches of 64 pupil kernels and complete captured plant steps, with
alternating ABBA/BAAB groups and a duplicate default control. Input staging,
changed-command CPU oracles, bitwise pupil comparisons, compilation, and warmup
are outside timing. Timed plant input is fixed and concurrency is one. Repeat
in fresh processes and inspect the complete plant as well as kernel timing.
The [local comparison](../benchmarks/results/platform/2026-10-21-sh-pupil-workgroups.toml)
records source hashes, raw samples, launch geometry, and dependency constraints.

Set `AOS_SH_MATRIX=1` to compare `(44,8,1,1)` and the unchanged control across
pupil resolutions and lenslet counts. `AOS_SH_RESULTS` becomes a filename prefix;
each case appends `-N<resolution>-L<lenslets>.toml`. Repeat in fresh processes.
The maintained 64-square, 8-lenslet example can also be selected directly:

~~~bash
julia --startup-file=no --project=test/cuda -e \
  'include("benchmarks/benchmark_sh_pupil_workgroups_cuda.jl"); benchmark_sh_workgroups(; pupil_resolution=64, lenslets_per_axis=8, groups=_SH_MATRIX_GROUPS)' cuda
~~~

For pupil occupancy counters, profile one warmed node in a captured plant:

~~~bash
AOS_SH_OCCUPANCY_GROUP=default ncu --clock-control none --cache-control none \
  --profile-from-start off --graph-profiling node --kernel-name-base demangled \
  --kernel-name 'regex:gpu_sh_explicit_pupil_stack_kernel_' --launch-count 1 \
  --set basic --section Occupancy \
  julia --startup-file=no --project=test/cuda \
  benchmarks/profile_sh_pupil_occupancy_cuda.jl cuda
~~~

Repeat with `AOS_SH_OCCUPANCY_GROUP=44x8`. Achieved occupancy measures active
warps during this kernel; it does not measure whole-plant GPU utilization.
Keep profiler durations separate from unprofiled timing results. The
[size matrix and occupancy results](../benchmarks/results/platform/2026-10-21-sh-pupil-matrix.toml)
retain the default: the candidate regresses several geometries despite its
pad-44 kernel improvement.

For execution architecture, use `profile_aos_gpu_plant.jl cuda both` with Nsight
Systems, `--capture-range=cudaProfilerApi`, `--capture-range-end=repeat:2:defer`,
and `--cuda-graph-trace=node`. Compare host submissions, kernel activity,
transfers, and gaps between checked-stream and captured execution. Node tracing
perturbs timing; profiler start/stop and report generation can dominate the
driver's printed elapsed time. Use the captured activity intervals for timeline
analysis and separate unprofiled runs for latency claims. The size-matrix report
also records this architecture comparison and its raw traces.

For a broader CUDA kernel assessment, run
`benchmarks/profile_gpu_kernel_patterns_cuda.jl /tmp/patterns.toml` in the CUDA
test environment. It samples atmosphere interpolation, separable DM passes,
geometric slopes, detector stencils, and Pyramid intensity reduction with the
production workgroup policy. Timings include an output reset and one kernel;
CPU execution of the same kernels checks backend parity. Set
`AOS_GPU_PATTERN_PROFILE=1` for warmed counter collection without latency timing.

`benchmarks/profile_pyramid_efficiency_cuda.jl` compares complete stream steps
for both propagation strategies. `AOS_PYRAMID_COMPLETION=cooperative` or
`blocking` overrides the benchmark process's AOS stream waits while preserving
completion boundaries. Without an override it measures the package policy.
The [RTX 3080 assessment](../benchmarks/results/platform/2026-10-21-gpu-kernel-efficiency.toml)
records kernel counters, numerical checks, raw traces, and a benchmark-only
geometric-slopes reassociation experiment. It distinguishes measured cases from
unprofiled algorithms and does not claim general numerical qualification.

Synchronous CUDA kernel phases use a blocking wait on the current stream. This
preserves completion and device-error checking while avoiding cooperative-wait
bookkeeping. The calling Julia thread blocks during that wait; low-level CUDA
callers can explicitly select `blocking=false` on `synchronize_backend!` when
task cooperation is required. Prepared graph submission/completion and the
captured replay allocation contract remain separate from dynamic KA launches.

The production geometric-slopes kernel still averages every original adjacent
OPD difference. For same-precision Float32/Float64 subapertures of at least five
pixels on grids of at most 32 × 32 subapertures, one 32-lane group computes
each result. Denser grids retain the original kernel because one group per
output can reduce throughput. Nonfinite or overflow-sensitive
data use the original serial summation order. Smaller subapertures, mixed
representations, and edge-masked slopes retain their serial implementation.
The CPU implementation is unchanged; parallel additions may round differently.

Run `benchmarks/benchmark_geometric_slopes_workflow_cuda.jl cuda` with
`AOS_GEOMETRIC_RESULTS=/tmp/geometric.toml` to measure the complete captured
DM/pupil workflow followed by public geometric slopes. The timed endpoint is
completed GPU slope storage; numerical-oracle host copies are outside timing.
The same driver also compares original and selected kernels with paired CUDA
event batches. `test/cuda/geometric_slopes.jl` covers numerical edge cases and
fixed-storage replay; `test/cuda/kernel_completion.jl` checks both wait modes.
`benchmarks/benchmark_geometric_slopes_scaling_cuda.jl cuda` sweeps output-grid
density independently, including cases that retain the original kernel. The
[completion and slopes results](../benchmarks/results/platform/2026-10-21-cuda-completion-slopes.toml)
record the final selection, repeated workflow measurements, numerical checks,
and separate unrestricted-pilot and final density sweeps.

Qualify a KA upgrade separately from workgroup changes. Registered CUDA 6.4.2
constrains KA to 0.9; a development CUDA tree with the same version string can
have different compatibility and allocation behavior. Record exact source
trees and retain the numerical, zero-allocation, and fixed-storage capture
gates before adopting a new stack.

The registered CUDA 6.5.0 / KA 0.10.3 pair was checked on Julia 1.13.3 and the
local RTX 3080. Captured launch alone allocated zero host bytes, but its prepared
blocking completion allocated 32 bytes; the existing two-node captured graph
step failed its zero-byte gate at 96 bytes. Allocation profiling attributed the
minimal completion's two 16-byte boxes to CUDACore's `drain_retired` callback.
The same completed replay and graph tests passed with CUDA 6.4.2 / KA 0.9.45.
The CUDA 6.4.2 / KA 0.9.45 pins were retained for that qualification. The
[qualification record](../benchmarks/results/platform/2026-10-26-cuda65-ka0103.toml)
retains the exact environments, reproducer, and observations. These are
allocation and correctness checks on a shared GPU, not latency measurements.

CUDA 6.5 retains captured memory through graph leases and defers finalizer
cleanup to ordinary tasks, including synchronization. AOS uses that public
capture/instantiate/launch path. The prepared AOS execution owner retains the
exact CUDA context and a nonblocking stream; it enters public scoped
context/stream helpers and captures on that stream explicitly on CUDA 6.5.
Scientific state and exact input/output bindings remain AOS-owned. A complete
frame still waits once at its publication boundary; splitting submission from
completion does not remove the readiness and device-error checks.

The retained context removes 64 bytes of repeated lookup allocation from the
measured CUDA 6.5 frame. After the readiness poll, AOS uses CUDA 6.5's public
completed-stream fast path, which retains epoch publication, output flushing,
resource draining and kernel exception checks. This avoids pre-wait GC and
memory-statistics work when the stream has already completed. CUDA 6.4 keeps its
qualified blocking completion policy. With the default CUDA synchronization
preference, these native adaptations reduce the measured complete captured
graph step from 96 to 16 host bytes on unpatched CUDA 6.5.
The remaining allocation occurs inside CUDA's resource-drain counter,
independently of AOS ownership. A surrounding `let`
repairs only the empty-drain fast path; concrete counter storage also avoids
the shared binding box on the measured execution path.

For reproducing the CUDA 6.5.0 qualification on its recorded AOS checkout,
this repository carries a four-line patch
with exact pristine/patched source hashes under `deps/patches/`. Materialize it
with `julia --startup-file=no scripts/prepare_cuda_dependency.jl`, then select
the generated `deps/cudacore-6.5.0` in an isolated environment using
`Pkg.develop(path=...)`. The setup checks UUID, version and complete source
trees, preserves the vendor license, and refuses to overwrite changed source.
It does not alter installed depot packages, replace methods during AOS loading,
or select the patch for downstream applications. Actual resource destruction
can allocate, so zero-byte claims
apply to the warmed, retained-resource paths with the corresponding tests.
The [ownership qualification record](../benchmarks/results/platform/2026-10-27-cuda-resource-ownership.toml)
retains the before/after measurements, exact source environments, release-count
tests, bootstrap checks and full CUDA 6.4/6.5 results.

The expanded [CUDA stack benchmark comparison](../benchmarks/results/platform/2026-10-27-cuda-stack-benchmarks.toml)
recorded three independent process runs that compared
reconstruction preparation, kernel and geometry cases, physical pyramid nodes,
and the current declarative GPI2 and Classic graph/HIL paths. The candidate's
fine GPI and Copper cases fail the unchanged zero-byte assertion in all three
runs. A clean 64-replay allocation trace identifies one 288-byte event in
Julia's timer-handle dictionary, reached by CUDACore's periodic resource
retirement task. This is separate from the active-drain counter allocation.
Short zero-byte probes do not establish process-wide zero allocation across
longer yielded waits, even when the optical owners retain their resources.

All six matched GPI2/Classic captured frame and photon-rate snapshots are
bitwise identical between the stacks. The benchmark retains raw samples,
histograms, numerical checks, failed attempts, source hashes and environments.
These are unpaced simulator/HIL service times on an exclusive compute GPU with
shared host CPU load; they exclude RTC transport and processing. Copper
coverage comprises the current optical-node cases: its legacy full-application
benchmark still requires AOS 0.2.1.

Do not treat SSH success, `CUDA.functional()`, or compilation alone as model
evidence. The test must execute the changed operation.

## Linux AArch64

Use the Raspberry Pi for changes that affect platform assumptions, packaging,
or generic CPU behavior:

~~~bash
ssh raspberrypi 'cd /path/to/AdaptiveOpticsSim.jl &&
  julia --project=. --startup-file=no -e "using Pkg; Pkg.test()"'
~~~

Record the exact checkout path, Julia version, architecture, and BLAS provider.
Do not run this target for unrelated documentation-only changes.

## Apple And Metal

AppleAccelerate and Metal use their dedicated environments under
`test/appleaccelerate` and `test/metal`. They are manual support questions, not
automatic consequences of CPU or AMDGPU qualification.

## Graph Validation

A GPU graph is admitted only when:

- every graph input and sparse parameter is native packed storage on the exact
  target
- every node supports that target
- node outputs and delayed storage can be allocated there
- execution stays inside the retained context
- no hidden host transfer or CPU fallback occurs
- one pending completion ticket prevents graph storage reuse

For native CUDA Graph or HIP Graph execution, additionally require:

- the adapter explicitly returns `GraphNodeCaptureSafe()`
- every recorded address remains fixed for the prepared run
- evolving replay state is device-resident
- the recorded device operation performs no dynamic execution-storage
  allocation, synchronization, result query, or host-side scientific-state
  mutation
- recorded and replayed work does not depend on a GPU host callback or
  AMDGPU HostCall
- Julia compilation, backend recording, and native graph instantiation remain
  cold preparation work; repeated replay uses the retained executable and
  bounded completion hooks
- replay with changed input-buffer contents produces the corresponding changed
  output
- every node in the graph explicitly satisfies the capture contract
- the ordered node sequence and delayed-link commits form one native executable

The lockstep HIL boundary intentionally owns host `Array` exchange buffers. A
completed GPU detector frame is copied to that host buffer only after successful
graph execution, and a complete validated command is copied back before the next
frame. For ordinary CUDA device arrays, host staging enqueues the copy on the
retained stream and completes it before publication. The boundary retains both
buffers through completion. Captured steady-state graph replay, complete HIL
frame/command cycles, and calibration exposures have separate zero-host-allocation
checks; this does not cover transport or an external controller. Other storage
kinds retain their ordinary backend copy behavior.

The modal OPD graph node uses the same numerical kernel as `combine_basis!`,
with completion owned by the prepared graph. Direct `combine_basis!` calls retain
their synchronous contract. CUDA regression tests cover signed cancellation,
pupil masking, nonfinite coefficients, changed commands, reset, and both
Float32 and Float64.

~~~bash
julia --startup-file=no --project=test/cuda test/cuda/hil_boundary.jl
~~~

See the [full-instrument CUDA capture validation](../benchmarks/results/platform/2026-10-21-instrument-capture-validation.md)
for measured Classic, Copper and GPI parity, staging allocations and service times.

Use `algorithm-graphs` for functional graph coverage and the generic backend
workload for measured frame service time:

~~~bash
julia --project=. test/ci/run_selected_tests.jl algorithm-graphs
julia --project=benchmarks --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmarks --startup-file=no benchmarks/benchmark_pre_hil_backend_latency.jl cpu local_cpu
~~~

Record the exact workload, target, resolution, noise settings, warmup, sample
count, and synchronization boundary. Captured execution requires an
accelerator backend and requires every node in the graph to qualify. Downstream
instrument packages own whole-graph profiling and must record submission,
completion-ticket wait, and target-ready service time separately.
AMDGPU stream execution retains the backend's ordinary HostCall-compatible
synchronization. Captured execution uses a blocking completion wait to avoid
host event/task allocation after replay; this is valid because capture
admission excludes HostCalls.
Do not compare submission against synchronized target-ready or host-ready
latency as though they were the same metric.

## Instrument replays

Use a sibling `adaptive-optics-simulations` checkout with its prepared
instruments and calibration data. Install the project registry. PipeWireAORTC
0.7.46 supports AOS 0.4 and AOC 0.18. The optical trains require Proper
0.4.7 or later in the 0.4 series.
Instantiate the instrument project once. The scripts run offline
on one Julia thread. They use the instrument compiler directly and need no
live RTC, HIL adapter or camera.

~~~bash
julia --project=test/instruments -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --threads=1 --project=test/instruments \
    test/instrument_replay.jl ../adaptive-optics-simulations
julia --startup-file=no --threads=1 --project=test/instruments \
    test/spiders_external_pupil.jl cuda ../adaptive-optics-simulations coronagraph
~~~

PipeWireAORTC verifies the source path and SHA-256 recorded in
`data/generated/node-defaults.json`. Keep the source at
`src/algorithm_graphs/node_defaults.jl`. Regenerate the metadata with
`julia --project=tools tools/export-node-defaults.jl` when the defaults change.

The [instrument replay](../test/instrument_replay.jl) accepts any subset
of `revolt-classic`, `revolt-copper`, `gpi2`, `gpi2-optical` and `cal2`
after the repository argument. Both REVOLT cases use five layers and a
480-sample pupil. Classic uses Fourier pixel integration. Copper uses a
modulated Pyramid and publishes fractional ADC codes. GPI2 uses a
three-layer profile and a 240-sample pupil. These cases propagate Fresnel
amplitude to the sensor. The separate GPI2 optical reference uses the
authored ground layer and the Proper science relay.

Each atmospheric replay loads the same initial phase screens into CPU and CUDA storage,
disables detector noise, then applies zero, positive and negative commands.
Check the mirror surfaces, complex pupil, photon rates, integrated flux,
camera conversion and reset. The science relay also checks the final image
and its flux. CAL2 uses the C-RED 2 optical grids for the low-order sensor
and both self-coherent camera branches. Each graph receives a flat pupil
and a tilted pupil. Check the integrated images, total flux and first
image after reset. For these graphs the warmed allocation checks cover
`step_graph!` and exclude staging and readout.

The [CUDA instrument benchmarks](../benchmarks/results/platform/2026-12-14-instrument-replay/README.md)
use a separate project with PipeWireAORTC 0.9. They time the configured
plants and the CPU parity cases separately. Only the Fourier Shack–Hartmann
replays exercise the experimental cuTile and MathDx pixel integrators.

The [sampling and calibration study](../benchmarks/results/platform/2026-12-14-instrument-sampling/README.md)
profiles the configured plants, checks Pyramid sensitivity and CAL2 sampling,
and compares captured optical trains on matched inputs. It distinguishes
the SPIDERS clocked simulation from its alternate full-exposure replay.

The [SPIDERS replay](../test/spiders_external_pupil.jl) compares both
chopping phases against separately stepped CPU graphs. It also checks
the raw contrast and throughput of each branch against an
[independent scalar calculation](../test/reference_propagation/README.md#spiders-coronagraph).
Each clear control removes just the focal mask, retaining the apodizer,
selected Lyot stop, pixel integration and camera crop.

The 2026-12-12 replay used the AOS 0.4.0 candidate, simulations revision
`321af0da`, Julia 1.13.5 and CUDA.jl 6.6.0 on an RTX 3080. The test
environment retained its previously resolved Proper 0.4.5 and PipeWireAORTC
0.7.45 packages and loaded AOS from the checkout. Neither dependency was
patched. This checks execution separately from dependency resolution.

The table gives maximum relative errors across the three commands. Field
and photon-rate errors use the image 2-norm. Flux uses the summed rate.
Every node was captured. Each warmed CUDA step allocated zero bytes on the
Julia heap and device. The largest quantized detector discrepancy was one
code. Copper's fractional frame agreed to within 5 × 10⁻⁴ relative.

| Graph | Nodes | Pupil field | Photon rate | Flux |
| --- | ---: | ---: | ---: | ---: |
| Classic | 5 | 1.16 × 10⁻⁵ | 2.62 × 10⁻⁶ | 1.08 × 10⁻⁶ |
| Copper | 5 | 8.28 × 10⁻⁷ | 9.26 × 10⁻⁷ | 8.23 × 10⁻⁷ |
| GPI2 | 11 | 7.90 × 10⁻⁷ | 4.26 × 10⁻⁷ | 2.20 × 10⁻⁷ |
| GPI2 optical reference | 12 | 3.28 × 10⁻⁷ | 1.58 × 10⁻⁷ | 2.62 × 10⁻⁸ |

The GPI2 science relay gave relative image and flux errors of at most
2.91 × 10⁻⁶ and 1.59 × 10⁻⁶. Across the three CAL2 branches the maxima
were 1.01 × 10⁻⁵ and 9.53 × 10⁻⁶. Each branch captured both nodes,
allocated zero host and device bytes in the warmed step and reproduced
the flat-pupil image exactly after reset.

Across 19 SPIDERS image and camera comparisons, the largest relative
image and flux errors were 3.42 × 10⁻⁶ and 2.69 × 10⁻⁶. Both chopping
phases repeated exactly after reset at 0 and 6 λ/D. After 64 warmups,
2,000 matched submissions allocated zero host and device bytes, including
pupil staging and the two camera callbacks. This measurement excludes
copying images back to the host for comparison.

The [SPIDERS curves](../benchmarks/results/platform/2026-12-12-optical-validation/spiders.svg)
and [sample values](../benchmarks/results/platform/2026-12-12-optical-validation/spiders.csv)
compare each backend to the same double-precision reference. The table
reports the maximum absolute relative error across 15 annuli for contrast
and ten source offsets for throughput.

| Chopping phase | CPU contrast | CUDA contrast | CPU throughput | CUDA throughput |
| --- | ---: | ---: | ---: | ---: |
| Fringed | 0.0966% | 0.0966% | 0.0266% | 0.0266% |
| Unfringed | 0.0585% | 0.0585% | 0.0212% | 0.0212% |

The fringed branch transmitted 4.41% of its clear flux on axis and the
unfringed branch transmitted 1.95%. Both transmitted 99.45% at 6 λ/D.
The largest contrast differences occurred at 1 λ/D and 3 λ/D respectively.

The [2026-12-13 SPIDERS replay](../benchmarks/results/platform/2026-12-13-cal2-geometry/spiders.toml)
used the AOS 0.4.3 candidate, registered Proper 0.4.6 and PipeWireAORTC
0.7.46. With Float64 geometry and ComplexF32 fields, maximum relative
errors against the same reference were as follows.

| Chopping phase | CPU contrast | CUDA contrast | CPU throughput | CUDA throughput |
| --- | ---: | ---: | ---: | ---: |
| Fringed | 0.000383% | 0.000373% | 0.000118% | 0.0000982% |
| Unfringed | 0.00372% | 0.00372% | 0.000114% | 0.0000971% |

Across the 19 CPU and CUDA comparisons the maximum relative image and
flux errors were 2.79 × 10⁻⁶ and 2.70 × 10⁻⁶. The 2,000 warmed CUDA
submissions again allocated zero measured host and device bytes.

### Check CUDA kernel capture

Use Nsight Systems with node-level tracing on the warmed replays. Check
each kernel's graph ID, node ID and originating CUDA API call. A captured
AOS node count alone cannot detect extra launches around the graph.
These commands use the same instrument environment as the checks above.

~~~bash
trace=$(mktemp -d)
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=stop \
    --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
    --output="$trace/spiders" julia --startup-file=no --threads=1 \
    --project=test/instruments test/spiders_external_pupil.jl cuda \
    ../adaptive-optics-simulations trace
AOS_TRACE_REPLAY=1 nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=repeat \
    --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
    --output="$trace/applications" julia --startup-file=no --threads=1 \
    --project=test/instruments test/instrument_replay.jl ../adaptive-optics-simulations
python3 benchmarks/check_cuda_capture.py "$trace"/*.sqlite
~~~

The [checker](../benchmarks/check_cuda_capture.py) associates work with
the host submission range by correlation ID. Each range must contain exactly
one graph launch and every recorded kernel must belong to it. It requires four warmed
steps per instrument graph and CAL2 branch. For SPIDERS it requires four
shared submissions and two independent submissions, one per chopping
phase. The SPIDERS ranges include external input handling, optical
propagation, validation, exposure accumulation and camera emission.
Preparation, reset and test-only CPU comparisons are outside the ranges.

Use `--timings` with the same checker to report calls per frame, summed
kernel durations and each kernel's share of device time. This option
accepts a subset of the profiles and still checks all submissions in
each supplied profile. Run the default command for full coverage.

The [0.4.0 capture counts](../benchmarks/results/platform/2026-12-12-optical-validation/cuda-capture.csv)
from Nsight Systems 2026.3.2 on the RTX 3080 cover 34 submissions. All
4,878 kernels had graph and node IDs and correlated to `cuGraphLaunch`.
Each REVOLT, GPI2 and CAL2 step issued one graph launch. SPIDERS issued
14 per shared submission and 15 per independent submission.

### SPIDERS complete exposure replay

The SPIDERS replay uses [automatic CUDA frame capture](proper-integration-guide.md#capturing-a-complete-exposure-on-cuda)
through ordinary instrument preparation. It checks that both detectors have
committed by the first CUDA callback. Only the timing benchmark reads
`AOS_CAPTURE_FRAME=0` to request `interleave_callbacks=true` for the control
measurements. The reference comparisons, coronagraph and trace always use
default delivery. Run timing separately from the profiler.

~~~bash
AOS_CAPTURE_FRAME=0 julia --startup-file=no --threads=1 --project=test/instruments \
    test/spiders_external_pupil.jl cuda ../adaptive-optics-simulations timing 2000 \
    > spiders-interleaved.toml
julia --startup-file=no --threads=1 --project=test/instruments \
    test/spiders_external_pupil.jl cuda ../adaptive-optics-simulations timing 2000 \
    > spiders-default.toml
~~~

The [timings](../benchmarks/results/platform/2026-12-12-optical-validation/spiders-frame-times.csv)
and [summary](../benchmarks/results/platform/2026-12-12-optical-validation/spiders-frame-summary.csv)
use the RTX 3080 and instrument versions above. The comparison ran ordinary
delivery first, then complete frames in the same Julia process. Each block
includes 2,000 timed submissions after 64 warmups. Both cameras and both
chopping phases are active. Each submission includes host pupil staging,
optical propagation, validation, detector readout, completion and two
callbacks. Test-only image copies and CPU comparisons run outside timing.

| Live inputs | Graph launches | Median before → after | p95 before → after |
|---|---:|---:|---:|
| Matched | 14 → 1 | 3.979 → 3.904 ms | 4.000 → 3.923 ms |
| Independent | 15 → 1 | 3.940 → 3.845 ms | 3.953 → 3.859 ms |

Nsight Systems recorded six launches for six warmed submissions. All 968
kernel executions belonged to those launches. The parent graph trades a
few extra device operations for fewer host decisions. Kernel counts rose
from 161 to 166 per matched frame and from 149 to 152 per independent
frame. Host event synchronizations fell from 12 and 13 respectively to
one. Each frame copied three status bytes back to the host. Pupil input
traffic stayed at 249,696 bytes per frame.

All four blocks allocated zero host and device bytes. All 19 comparisons
against independent CPU propagation produced identical error values before
and after capture. The maximum relative image error was 3.42 × 10⁻⁶ and
the maximum relative flux error was 2.69 × 10⁻⁶.

A separate run through the default `prepare_external_pupil` and
`step_external_pupil!` calls reproduced all 19 comparisons. Over 2,000 frames
per route, the medians were 3.915 ms matched and 3.852 ms independent.
Neither route allocated host or device memory during warmed replay.

The host allocation check covers the entire Julia process. During a later
interleaved control run, a 12,000-frame allocation profile traced intermittent
allocations to Julia timer callbacks and CUDA.jl resource cleanup while the
caller yielded. Both routes subsequently passed the zero-byte check. If a
block reports nonzero bytes, inspect the allocation stacks before attributing
them to frame submission.

## Performance Evidence

Separate:

- compilation and first use
- warmed service time
- allocation
- device submission
- synchronization/host readiness
- explicit transfer
- end-to-end application latency

Use multiple repetitions and report distributions, not a single best sample.
A self-paced closed-loop benchmark measures service cost; it is not
fixed-arrival latency and does not establish overload behavior.

Historical artifacts remain attached to their recorded revision. If the
implementation they measured was removed, label them historical rather than
using them as current qualification.

For shared external-pupil propagation, the two-branch replay isolates input
comparisons and host waits. The SPIDERS monochromatic replay exercises the
same submission in a 1024 × 1024 optical train with a measured DM, chopped SCC,
LLOWFS, pixel integration, and two detector responses. It checks which graph
actually ran and compares the emitted products with independently stepped CPU
paths. [Two-branch measurements](../benchmarks/results/platform/2026-12-09-external-pupil-validation/validation.md#matched-branch-submission)
and [SPIDERS replay](../benchmarks/results/platform/2026-12-09-external-pupil-validation/simulation-replay.md)

For a focused target-ready profile of the retained Pyramid plant boundary,
run both modulation strategies with scalar indexing disabled:

~~~bash
ADAPTIVEOPTICS_PROFILE_BACKEND=cuda ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  julia --project=test/cuda --startup-file=no \
  scripts/profile_pyramid_plant_runtime.jl

ADAPTIVEOPTICS_PROFILE_BACKEND=amdgpu ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  julia --project=test/amdgpu --startup-file=no \
  scripts/profile_pyramid_plant_runtime.jl
~~~

Wrap the same command with Nsight Systems or ROCprofiler when collecting a
timeline. Use Nsight Compute for CUDA kernel-counter investigation after the
timeline identifies the kernel of interest. The script reports synchronized
target-ready time and warmed host allocation; it does not claim an arrival-rate
deadline or include an AOS/FGA device-resident bridge.

For the retained Bi-O-edge plant boundary, use the corresponding prepared
optics-plus-acquisition driver. Its CPU mode also emits a warmed Julia sampling
profile:

~~~bash
ADAPTIVEOPTICS_PROFILE_BACKEND=cpu ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  julia --project=. --startup-file=no \
  scripts/profile_bi_o_edge_plant_runtime.jl

ADAPTIVEOPTICS_PROFILE_BACKEND=cuda ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  julia --project=test/cuda --startup-file=no \
  scripts/profile_bi_o_edge_plant_runtime.jl

ADAPTIVEOPTICS_PROFILE_BACKEND=amdgpu ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  julia --project=test/amdgpu --startup-file=no \
  scripts/profile_bi_o_edge_plant_runtime.jl
~~~

The Bi-O-edge driver requires zero warmed Julia heap allocation for one
complete CPU target-ready step. Direct GPU stream execution reports its Julia
launch overhead; zero host allocation, including completion, is a captured
CUDA/HIP Graph replay contract. Existing captured plant-graph drivers validate
that contract for the Shack-Hartmann graph. This Bi-O-edge driver exercises
direct streams and makes no Bi-O-edge graph-capture claim. Use the CUDA run as
the primary accelerator profile and the AMDGPU run as the secondary
portability profile. The measured replay is marked as
`aos_bi_o_edge_plant`; CUDA also uses the profiler API, and AMDGPU uses the
ROCTx profiler controls, so vendor tools can select only the warmed repeated
region.

Use the same procedure for the retained Zernike phase-spot plant boundary:

~~~bash
ADAPTIVEOPTICS_PROFILE_BACKEND=cpu ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  julia --project=. --startup-file=no \
  scripts/profile_zernike_plant_runtime.jl

ADAPTIVEOPTICS_PROFILE_BACKEND=cuda ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  julia --project=test/cuda --startup-file=no \
  scripts/profile_zernike_plant_runtime.jl

ADAPTIVEOPTICS_PROFILE_BACKEND=amdgpu ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  julia --project=test/amdgpu --startup-file=no \
  scripts/profile_zernike_plant_runtime.jl
~~~

This driver includes only phase-spot optical formation and complete noiseless
detector acquisition. Registered FGA evidence covers Zernike pupil-signal
estimation and captured CUDA/HIP Graph replay. The AOS direct-stream driver
makes no standalone Zernike plant graph-capture claim. Its selected profiler
region is `aos_zernike_plant`.

The retained Curvature plant uses the same procedure and profiles complete
paired-defocus formation plus packed detector acquisition:

~~~bash
ADAPTIVEOPTICS_PROFILE_BACKEND=cpu ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  julia --project=. --startup-file=no \
  scripts/profile_curvature_plant_runtime.jl

ADAPTIVEOPTICS_PROFILE_BACKEND=cuda ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  julia --project=test/cuda --startup-file=no \
  scripts/profile_curvature_plant_runtime.jl

ADAPTIVEOPTICS_PROFILE_BACKEND=amdgpu ADAPTIVEOPTICS_PROFILE_STEPS=1000 \
  julia --project=test/amdgpu --startup-file=no \
  scripts/profile_curvature_plant_runtime.jl
~~~

The AOS driver requires zero warmed CPU heap allocation and makes no standalone
plant graph-capture claim. Registered FGA 0.5 evidence covers paired-image and
paired-channel estimation, including captured CUDA/HIP Graph replay. The
selected AOS profiler region is `aos_curvature_plant`. Use CUDA for tuning
and AMDGPU for portability checks.

## Release Entry Point

~~~bash
./scripts/run_release_validation.sh
~~~

Optional tracks are explicit:

~~~bash
ADAPTIVEOPTICS_VALIDATE_EXAMPLES=1 ./scripts/run_release_validation.sh
ADAPTIVEOPTICS_VALIDATE_AMDGPU=1 ./scripts/run_release_validation.sh
ADAPTIVEOPTICS_VALIDATE_CUDA=1 ./scripts/run_release_validation.sh
~~~

Run local validation before publishing. Use at most one justified exact-head
GitHub validation run for a PR, and record local commands/results in the PR.

## Acceptance Rule

Promote a backend claim only when the exact changed algorithm executes on the
named hardware, scalar indexing is disabled where applicable, residency and
completion are checked, and numerical/statistical comparison is within the
declared policy.

## High-contrast optics

Run the CPU selectors from the project root on Julia 1.13. The optional
hardware driver compares fields, powers, signed tangents, adjoints, actuator
columns, polarization and coherent coupling with scalar and independent
references. It also loads Proper for the planar tangent tests.

```sh
julia --threads=1 --project=. test/runtests.jl core-optics high-contrast coronagraphy vector-optics ka-cpu
julia --threads=1 --project=test/proper test/proper/runtests.jl
julia --threads=1 --project=. benchmarks/benchmark_high_contrast.jl cpu
```

Create a disposable hardware project per accelerator to keep Proper optional.
For AMDGPU substitute `amdgpu` for `cuda` in the first command.

```sh
backend=cuda
envdir=$(mktemp -d)
sed "s|path = \"../..\"|path = \"$PWD\"|" test/$backend/Project.toml > "$envdir/Project.toml"
julia --project="$envdir" -e 'using Pkg; Pkg.add("Proper")'
julia --threads=1 --project="$envdir" test/high_contrast_backend.jl "$backend"
julia --threads=1 --project="$envdir" benchmarks/benchmark_high_contrast.jl "$backend"
```

Use a quiet device and a single BLAS thread. The benchmark compares the
same angular samples in an even centered FFT and an explicit matrix
quadrature. The FFT forms its whole grid. Cropping for comparison occurs
outside timing. The projection calls include completion. Keep standalone
operator results separate from captured graph timings. See the
[qualification record](../ANALYSIS_PLAN.md) for the grids and versions
tested. The [application examples](../examples/integrations/high_contrast/README.md)
use registered AOC 0.18.1 or a later 0.18.x release.

### WP25–30 bounded optical workflows

The clean public development worktrees under `wp-calibration` started on
`codex/wp19-24` at AOC `19b0687fe858df1e879237d08562c3d225a95d25` and
AOS `4e5d0e94e53e1b3e5c9a21792ac1a5a8f1f07513`. AOS 0.4.12 requires
AOC 0.18.7 or a later 0.18.x release. The private checkout was excluded. AOC's
`MIGRATION.md` gives the independent SPECULA inputs and numerical results.

Validation on `rtc` used Julia 1.13.5, Ryzen 9 9950X3D, GeForce RTX 3080
(10 GiB), driver 620.70.10, CUDA.jl 6.6.0, CUDA runtime 13.5.0 and
KernelAbstractions 0.10.9. Use a disposable environment with both packages
developed by path. Add Aqua, CUDA, DelimitedFiles, FixedSizeArrays,
KernelAbstractions, SpecialFunctions and YAML. Set `env` and `aoc` to
absolute paths and run from AOS. Run AOC's Pkg.test() and manual separately.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export POCL_CACHE_DIR="$env/pocl"
julia --startup-file=no --project="$env" test/runtests.jl quality core-optics high-contrast atmosphere calibration-workflows wfs-lift ka-cpu
for suite in operators lift; do
    julia --startup-file=no --project="$env" "$aoc/test/cuda/runtests.jl" "$suite"
done
julia --startup-file=no --project="$env" -e '
    import CUDA, AdaptiveOpticsSim as S, AdaptiveOpticsCalibration as C
    CUDA.allowscalar(false)
    include(joinpath(pkgdir(C), "test", "nonlinear_calibration.jl"))
    include("test/bounded_optics.jl")
    include("test/matrix_free_lift.jl")
    include("test/operator_calibration.jl")
    for (array, backend) in ((Array, S.Backends.CPUBackend()),
                             (CUDA.CuArray, S.Backends.CUDABackend()))
        NonlinearCalibrationTests.exercise(array)
        BoundedOpticsTests.exercise(array, backend)
        MatrixFreeLiFTTests.exercise(array, backend)
        OperatorCalibrationTests.exercise(array, backend)
    end'
julia --startup-file=no --project="$env" "$aoc/benchmark/nonlinear_calibration.jl" cuda
julia --startup-file=no --project="$env" benchmarks/bounded_optics.jl cuda
```

The seven CPU selectors passed 3,852 checks during development and the
AOC CUDA selectors passed 693 and 105. The final paired run passed 437 CPU
and 433 CUDA checks, with scalar indexing disabled on CUDA. The extra
four CPU checks compare nonlinear coefficients to explicit dense QR.
The final AOC CPU suite passed 6,054 checks and its manual built. These
counts use the printed test summaries and overlap. The final source,
test and benchmark copies were verified by SHA-256 against the worktrees.

The paired checks cover both floating precisions for the nonlinear fit,
coherent field and intensity products, asymmetric probes, measured mirror,
and blocked products. They include a final partial block and a held-out
command after rank-one correction. The compact screen check uses Float64,
seed 301, 9 samples and an 11-sample stencil. It checks all four predictors,
the innovation covariances and identical final phase and noise arrays
after signed shifts on each backend. The CPU and GPU random streams are
compared to their own full representations.

Warmed Float64 medians on the shared host are in microseconds. Each row
uses three preparations and seven applications with CUDA synchronization.
Host bytes are Julia allocations per application. Costs include the
specified transfers. These small problems do not establish crossover sizes.

| Case | CPU setup | CPU apply | CUDA setup | CUDA apply | Host bytes CPU / CUDA |
|---|---:|---:|---:|---:|---:|
| WP25 nonlinear | 40.6 | 170 | 819 | 2,767 | 2,624 / 238,432 |
| WP26 two channels | 18.8 | 3.16 | 331 | 251 | 8,064 / 17,920 |
| WP27 streamed QR | 1.04 | 1,520 | 1.20 | 875 | 1,699,216 / 1,478,008 |
| WP28 measured | 21.8 | 1.22 | 51.0 | 34.9 | 80 / 3,088 |
| WP28 dense | 24,318 | 17.2 | 26,530 | 13.0 | 0 / 560 |
| WP29 projected width 1 | 864 | 1.69 | 2,731 | 33.5 | 0 / 1,280 |
| WP29 projected width 8 | 899 | 1.68 | 3,882 | 42.3 | 0 / 1,280 |
| WP29 KL width 1 | 193 | 3.21 | 2,017 | 70.4 | 0 / 6,032 |
| WP29 KL width 2 | 90.3 | 3.21 | 1,925 | 69.8 | 0 / 6,240 |
| WP30 full | 2,777 | 0.36 | 3,830 | 64.6 | 0 / 1,680 |
| WP30 compact | 2,706 | 0.39 | 3,561 | 64.6 | 0 / 1,680 |

* **WP25.** The 16 × 16 rate fit with two selected modes took four outer
  solves and eight total inner iterations. Coefficient error was below
  3.81 × 10⁻¹⁷ m, final weighted residual below 2.51 × 10⁻¹⁰ and relative
  normal residual below 1.35 × 10⁻¹⁵. Setup includes workspace allocation.
  The two dense Jacobian buffers alone would occupy 8,192 bytes.
* **WP26.** Two 4 × 4 incident grids, 3 × 5 focal crops and two modes
  produced relative field error below 3.3 × 10⁻¹⁶. Setup builds both trains.
  The explicit 30 × 2 complex response occupies 960 bytes. Directional
  evaluation retains the optics and junction scratch.
* **WP27.** Replay two distinct pairs eight times over 4,096 samples.
  The maximum field error was below 5 × 10⁻¹⁶. Setup prepares the plan.
  The fit includes the 229,376-byte QR summary transfer and final host
  diagnostics on CUDA. Full intensity and field inputs would use 3 MiB.
  Exposure simulation and command adoption are excluded.
* **WP28.** For 64 planes of 9 × 9 samples on a 64 × 64 pupil the measured
  map retains 50,688 bytes and uses 5,256 scratch bytes. The dense example
  expands the original Float32 resampling to Float64 for application and
  retains 2,097,152 bytes. Both start from host samples. Relative OPD
  difference was below 1.76 × 10⁻⁸. Repeated CUDA products favored dense.
* **WP29.** The 1,024 × 32 full trial fit retained all 32 directions,
  with relative command error below 2.8 × 10⁻¹⁵. Setup includes decomposition.
  The KL run used a 16 × 16 pupil, four commands, three seeds and two
  retained modes. FFT storage was 16,384 or 32,768 bytes and the relative
  Ritz residual was below 7 × 10⁻¹⁶. Setup includes the host spectrum and
  reduced eigensolve. Apply measures the resulting synthesis or inverse.
* **WP30.** At screen size 17 and stencil size 19, four boundary operators
  retained 146,560 bytes with diagnostics and 34,048 bytes without them.
  Application measures one positive x shift. Both builds form the same
  host covariance matrices and factors.

For the complete AOC and AOS benchmark processes respectively, sampled
Linux VmHWM reached 2,069,712 and 2,827,236 KiB. Per-process device memory
reported by nvidia-smi reached 272 and 266 MiB. These process measurements
include compilation, CUDA context and allocator effects. Sampling about
every 0.5 s can miss brief peaks. The array counts above describe only
the named buffers. Recheck performance with deployment sizes and reuse.

### WP31 representation assessment

The 2026-12-21 UTC run on rtc used public AOC 6bdb5cc and AOS 64c4a515
(both clean on codex/wp19-24 before WP31), with the benchmark changes
in this tree. Julia 1.13.5, OpenBLAS ILP64, KernelAbstractions 0.10.9,
CUDA.jl 6.6.0, runtime 13.5, driver 620.70.10, Linux 6.12.122+deb13-amd64,
Ryzen 9 9950X3D, CPU 14, powersave governor and RTX 3080 10 GiB.
One Julia and BLAS thread, one operation outstanding, scalar CUDA indexing
disabled. The host was shared. We excluded a run with a second GPU job.
One-second process samples can miss short overlaps and memory peaks.

Use sibling public checkouts AOC and AOS, and a temporary Julia environment.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
julia --startup-file=no --project=env -e '
    using Pkg
    Pkg.develop([PackageSpec(path="AOC"), PackageSpec(path="AOS")])
    Pkg.add(["CUDA", "DelimitedFiles", "KernelAbstractions"])'
for backend in cpu cuda
do
    taskset -c 14 julia --startup-file=no --project=env AOS/benchmarks/representation_costs.jl "$backend"
done
WP31_BLOCKING=1 taskset -c 14 julia --startup-file=no --project=env AOS/benchmarks/representation_costs.jl cuda
```

Times in µs include the final stream wait. The CUDA column below uses
a blocking final wait. The TSV also includes the default cooperative wait.
After compilation and warmup we reversed order in round two of three.
Setup has one timed call per round. Application has seven. We report pooled
medians, with raw samples in execution order for dispersion and maxima.
Host bytes measure a separate warmed call excluding the final wait.
Setup rows use zero placeholders for error and array sizes. Payloads
exclude shared inputs, products, library pools and allocator overhead.
These closed-loop timings cannot establish fixed-rate deadlines.

The [samples](../benchmarks/results/wp31.tsv) use the REVOLT-like
benchmark assets. The 277 active metre commands are extrapolated and
scattered into a 19 × 19 grid on an 8 m aperture, with Float32 Gaussian
width 0.3 and fixed support. The frame includes pupil reset, command map,
actuator preparation, OPD replacement, I-band diffraction through 16 × 16
Shack–Hartmann lenslets with padding two and acquisition of one noiseless
electron-count mosaic. The two cases use 8 or 22 pixels per lenslet.
Inputs are resident. There is no atmosphere, feedback, transport, pacing
or hardware acquisition here. These two samplings of the fixture do not
qualify another instrument or a deployed RTC.

We checked the original and reversed command vectors against dense CPU
frames, with independent saved outputs and poisoned destinations. Relative
errors were below 3 × 10⁻⁷ for OPD and 1.24 × 10⁻⁶ for the frame.
The Float32 guards of 2 × 10⁻⁵ and 2 × 10⁻⁴ allow for reordered sums
and optical propagation. A command change must affect the frame by
more than 10⁻³ relative. The isolated surface starts after scattering.

| Pupil | Backend | Operation | Dense | Direct analytic | Factored |
|---|---|---|---:|---:|---:|
| 128 | CPU | surface | 222.31 | 30658.11 | 3.35 |
| 128 | CPU | frame | 440.03 | 17922.10 | 178.44 |
| 128 | CUDA | surface | 45.78 | 30.75 | 22.13 |
| 128 | CUDA | frame | 88.57 | 76.32 | 67.89 |
| 352 | CPU | surface | 3612.01 | 234454.15 | 34.99 |
| 352 | CPU | frame | 5731.99 | 137194.01 | 1915.79 |
| 352 | CUDA | surface | 269.09 | 91.89 | 23.37 |
| 352 | CUDA | frame | 342.86 | 164.32 | 99.92 |

At 352 the factored frame round medians range from 1909 to 1918 µs on
CPU and 99.74 to 100.58 µs on CUDA. The default CUDA wait measured
7998.62 µs for the isolated dense surface and 343.51 µs for its frame.
Changing only the final wait brought the surface down to 269.09 µs.
The CPU analytic surface also took longer in isolation than within the
full frame. The cause remains unresolved. Never subtract these separate
measurements to infer the cost of a stage.

At 352 the sampled matrix requires 178,917,376 bytes. Direct evaluation
reads 126,792 bytes of geometry. Factors and mask need 177,408 bytes,
plus 26,752 scratch. The fixture retains all alternatives for parity.
A regular mirror keeps the analytic geometry as well as the factors,
sharing the mask. CUDA keeps an additional host geometry copy of
126,792 bytes. The CPU aliases that geometry. Sampled host VmHWM reached
1,442,628 KiB CPU and 2,171,704 KiB CUDA across both wait policies.
Sampled GPU memory reached 428 MiB. These include runtime and setup.
Warmed CPU frames allocated zero bytes. Host allocations for CUDA frames
are in the TSV and exclude the final stream wait.

The default plant already includes the factors. At 352 its median build
cost was 1628 µs CPU and 973 µs CUDA. Rebuilding just the factors took
47 and 57 µs. Materializing the dense alternative added 113865 and 401 µs.
Keep the regular-grid factored path for both tested sizes at any positive
reuse. For an irregular mirror where it is inapplicable, benchmark direct
evaluation before materializing on CUDA. The CPU direct cost warrants
checking a sampled matrix if storage permits. Measure the actual irregular
geometry before extrapolating. No change to production defaults follows.

For the next investigation, profile the remaining factored frame as a
whole. On CUDA first distinguish scheduling and stream waits from optical
work. The paired AOC design records modal and empirical crossovers.

### WP32 weighted mirror fits

Use measured costs for the selected device and complete weighted solve.
A separable Gaussian grid maps physical commands C to P ⊙ (X C Yᵀ) in
metres. Its adjoint maps samples Z to Xᵀ (P ⊙ Z) Y. The command transform
and its transpose belong to the weighted solver. Clipping remains outside
this linear operation. Reprepare after changing geometry. Borrow only the
read-only bases and use separate solve workspaces. The native influence
operator remains the default and covers nonseparable registrations.

The paired checkout started at AOS 06fdbaaf on codex/weighted-mirror
(clean worktree `rtc-main/aos-weighted`) with AOC 0.18.9 at fd6be9f.
Use Julia 1.13.5 with AOS, AOC, DelimitedFiles, KernelAbstractions, FFTW
and CUDA in the environment. The paired replays
use one Julia, BLAS and FFTW thread on rtc's Ryzen 9 9950X3D housekeeping
CPU 14. The GPU was an RTX 3080 with CUDA.jl 6.6.0 and runtime 13.5.
Each CUDA driver disables scalar indexing. Run one workload at a time.

```sh
for b in cuda cpu; do
    OPENBLAS_NUM_THREADS=1 taskset -c 14 julia --startup-file=no -t1 --project=env benchmarks/weighted_mirror.jl "$b" "benchmarks/results/wp32-$b.csv"
done
```

The [CPU](../benchmarks/results/wp32-cpu.csv) and
[CUDA](../benchmarks/results/wp32-cuda.csv) fixtures use a 4×4 command
grid, Gaussian width 0.3 in pupil-radius units and central obstruction 0.2.
They test WP31 pupil samplings, with fewer commands than the WP31 plant.
The known signal has a 10 nm command scale and a deterministic 1 nm
sample perturbation. Whitening ramps from 0.5/N to 1/N where N is the
pupil side. This keeps the objective comparable across samplings. Use
unit damping and identity command transform. The regression separately
checks a coupled transform with a disabled command coordinate.

Force each candidate through RepresentationChoice. Compare against a
Float64 CPU solve using independently sampled columns. Recompute both the
weighted residual norm in metres and the relative normal residual. Check
fresh and reused output, reversed data and failure without committing
commands. Stop at relative normal tolerances 10⁻⁴ and 10⁻⁹ respectively
for Float32 and Float64. Setup includes response selection, construction,
result and scratch allocation for an existing mirror. Response bytes count
backend coefficients including borrowed arrays, separately from solve
scratch. Exclude common weights, plant, results and library caches.

For each case take 201 warmed synchronized samples. The p99 is descriptive
with two samples above it. Host allocation counts use Julia's @allocated
and device requests use CUDA.@allocated. Stream events include gaps between
kernel submissions, including solver reductions. The final host wait covers
the closing event and synchronization only. Do not add these overlapping
intervals or infer a real-time bound from a shared housekeeping CPU.

The AOC tag v0.18.9 at 3a48b62 and the registered package have the
same tree as fd6be9f. The CPU and CUDA masked fits were checked again
after registry resolution. The AOS baseline advanced from 06fdbaaf to
9942e712 with CAL2 benchmark data only.

| Precision | Pupil | CPU analytic / dense / factored (µs) | CUDA analytic / dense / factored (µs) |
|---|---:|---:|---:|
| Float32 | 128² | 7,128 / 113 / 51 | 7,729 / 300 / 376 |
| Float32 | 352² | 53,293 / 852 / 478 | 56,657 / 396 / 422 |
| Float64 | 128² | 10,107 / 355 / 125 | 51,346 / 489 / 1,135 |
| Float64 | 352² | 75,581 / 2,369 / 1,329 | 390,814 / 828 / 56,015 |

Median complete solve times favor factors on CPU and dense storage on
CUDA for this small command grid. The large 352² Float64 CUDA cost also
appears in the stream span (56.01 ms). The final host wait accounts for
only 5 µs. We have not isolated the cost within the solve. No default
changes follow from this fixture. The largest relative command errors
were 2.60 × 10⁻⁵ and 3.15 × 10⁻¹⁰ respectively. Convergence took three
and five iterations. Factored CPU calls allocated 1,296 and 1,872 host
bytes, independent of pupil size. At 352² Float32, factors and solver
scratch together used 2,990,856 bytes versus 9,912,576 bytes for dense.

Batch and streamed residual corrections reuse the same forward and
adjoint model products. Partial KL could also avoid materializing
columns when both actions are needed. Their rank, batching, storage and
reuse patterns differ from this solve. Defer extending those AOS paths
until separate parity and complete-workload comparisons are available.

### WP34 Shack–Hartmann occupancy

A compact batch can omit invalid lenslets only while its prepared layout
is current. Restore the full detector mosaic, including zero optical samples
at invalid lenslets, before applying detector background and noise. Evaluate
the complete command-to-detector path at both WP31 samplings. Time setup
and FFTs separately and retain the full-grid implementation unless a
repeatable complete-frame advantage justifies changing it.

Use the WP32 host and software environment with AOS 5f26a388,
registered AOC 0.18.9 (3a48b621), FFTW.jl 1.10.0 and housekeeping
CPUs 12 and 14 for the series. Work began in a clean checkout at 06fdbaaf on
`codex/sh-occupancy` in `rtc-main/aos-sh`. Run sequentially with
cooperative CUDA synchronization for the trial and final wait.

```sh
for b in cpu cuda; do
    AOS_BLOCKING_WAIT=0 OPENBLAS_NUM_THREADS=1 taskset -c 14 julia --startup-file=no -t1 --project=env benchmarks/lenslet_batches.jl "$b" "benchmarks/results/wp34-$b.csv"
done
```

The fixture uses the WP31 16×16 lenslet plant, both pupil samplings,
the same extrapolation and command scatter, a factored physical mirror,
one natural guide star and unbinned detector acquisition. Reprepare after
each mask change. The tests reject the old layout, poison the destinations,
change commands, compare every pixel with the production frame and check
the full mosaic again with dark current and seeded read noise. Invalid
optical pixels stay zero and the detector still samples them.

Both trial paths use the same packing and cell-overlap sampler. The full
batch packs zeros for invalid lenslets. The compact batch uses a list of
valid column-major indices and a reverse lookup during mosaic assembly.
The original production algorithm is timed alongside each trial. Compare
against that reference before drawing conclusions about deployment.
Each row reports 101 complete frames and medians for six stages within
31 separate instrumented frames. CPU stamps are host times. CUDA stamps
are same-stream event intervals, including submission gaps. The final host
wait is separate. All durations in these tables are in microseconds.

Plant setup is a second construction. Batch setup covers preparation of
the extra arrays, lookup and FFT plan on an existing layout. Peak storage
here counts live microlens workspace arrays and the extra batch arrays
coexisting in a replay. Laser and grouped-source counts are subsets of
the original workspace. The scope excludes shared plant and detector
arrays, validation copies, FFT library scratch and allocator reserves.

The [CPU sweep](../benchmarks/results/wp34-cpu.csv) matched the
production frame exactly in all 24 cases with zero warmed frame
allocations. Both precisions and samplings put the observed change
in preference between 31 and 216 active lenslets. With 22 pixels per
lenslet in Float32, compact versus production medians were 504 versus
1413 µs at 31, 2207 versus 1926 µs at 216 and 2544 versus 1992 µs at
256. At 31 the experimental full FFT took 934 µs and the compact FFT
111 µs. Mosaic assembly still took 213 µs in the compact case.

The [CUDA sweep](../benchmarks/results/wp34-cuda.csv) also reproduced
all 24 frames exactly. At 22 pixels in Float32 the sparse compact
median was 73.8 µs against 92.2 µs in production. The stream interval
was 70.7 µs and the final host wait 6.6 µs. They overlap. At 216 valid
lenslets compact took 98.8 µs against 96.1 µs. For Float64 at high
occupancy the trial's cooperative wait inside assembly stretched that
event interval to about 7.6 ms before detector submission. Production
uses a blocking wait there. Do not use this difference to estimate
kernel speed or a crossover. The harness supports
`AOS_BLOCKING_WAIT=1` for a future matched comparison. CUDA data
precede the setup warmup adjustment and include 4192–4832 host bytes
and 24–48 device bytes per trial frame. Allocation-free CUDA execution
remains unproven.

Keep the current full-grid implementation. Sparse layouts merit a
separate matched comparison before selecting a threshold. Only one
sparse pattern was tested. At 22 pixels in Float32 the original
12,951,860 bytes include 6,443,024 for grouped sources and four for
laser arrays. The compact replay at 31 adds 482,424 bytes while the
full batch adds 3,969,024. No laser savings of consequence are available
here. A single-source fixture cannot establish that the shared workspace
can omit grouped storage for all future preparations. Keep those
allocations at setup and leave graph ownership unchanged.

### WP37 first-drift support

A compact entrance array defines exact zeros outside its rectangle by
construction. Only that first transform may omit those columns. Full-grid
inputs, changed dimensions and later drifts require full propagation.
Use paired complex fields, phase, flux and detector output as correctness
checks before comparing whole-camera latency.

Use the WP32 host and software environment with AOS 5f26a388,
registered AOC 0.18.9 (3a48b621), FFTW.jl 1.10.0 and housekeeping
CPU 12 for CPU trials and 14 for CUDA. The clean starting checkout was `rtc-main/aos-fresnel`
at 06fdbaaf on `codex/entrance-support`.

```sh
for b in cpu cuda; do
    core=12
    if [ "$b" = cuda ]; then core=14; fi
    AOS_BLOCKING_WAIT=0 OPENBLAS_NUM_THREADS=1 taskset -c "$core" julia --startup-file=no -t1 --project=env benchmarks/entrance_camera.jl "$b" "benchmarks/results/wp37-$b.csv"
done
```

This sampled near-field camera uses a 12 mm entrance width at 1.55 µm,
a 40 mm first drift, an ideal 300 mm lens, a second full 300 mm drift
and a noise-free, unit-efficiency, one-second detector. It is a numerical
replay of a compact pupil relay. No broadband or hardware accuracy is
inferred. The rectangular entrance has p−2 rows and p columns. The two
tilts have asymmetric amplitude and nonzero opposite corners. A full
replacement with light in column one must follow the full path.

Compare native dense and separable-axis transfers, a full transposed pair,
and FFTW measured plans on CPU with two compact variants. Strided expands
the strip before transforming dimension two. Pruned expands while
transposing. Both restore the complete field before the lens. Only the
bound packed array can use a compact path. Input support is never inferred
from a threshold. The phase diagnostic reports maximum wrapped differences
where reference amplitude exceeds 1% of its peak. The complex field and
detector errors are relative norms over the entire grid. Flux compares
the detector sum with the incident squared norm.

Each row reports common camera preparation and incremental first-drift
setup in ms. The FFT pair includes packing and layout changes. Drift adds
the transfer multiplication. Frame timing includes the downstream optics
and acquisition. Report medians in µs and synchronized frame spread.
Live peak bytes count simultaneously required arrays for one replay,
including detector buffers and both transfer representations. Exclude
validation copies, vendor FFT work areas and allocator reserves. Extra
bytes cover the layout-dependent strip and spectrum. FFTW wisdom may be
reused within a run. Setup is a single observation per case.

The CPU sweep pairs FFTW estimate and measured planning for the full
dense, full transposed, strided and pruned transforms. The separable
transfer uses native plans. Every CPU variant uses the same measured
full plan for the downstream drift. CUDA uses cuFFT with scalar indexing
disabled. Each timing series has 31 samples except the 3072² CPU cases
with nine. Treat their p99 as a description of this sample only.
The two unknown-support checks replace the packed input with a full
array or the propagation buffer itself, each illuminated at (1, 1).

For incremental setup cost Δt and positive frame saving Δf in the
same units, the first frame count covering setup is ceil(max(0, Δt)/Δf).
Common setup cancels within each pair. A slower frame has no sustained
payback. Shared planning wisdom and trial order limit these estimates.

The [CPU sweep](../benchmarks/results/wp37-cpu.csv) favored the measured
strided strip over the fastest full path (measured dense) at all six
points. Entries are median full → compact frame times in ms followed
by estimated setup payback in frames.

| Grid | Float32 | Float64 |
|---|---:|---:|
| 512² | 1.932 → 1.815 (5) | 2.973 → 2.756 (5) |
| 1024² | 8.132 → 7.721 (4) | 16.693 → 11.987 (11) |
| 3072² | 129.867 → 122.112 (18) | 220.357 → 203.559 (2) |

The 1024² Float64 full frame had a 27.6 ms p99. Its median advantage
for pruning exceeds the isolated drift saving, so avoid attributing the
entire gap to FFT work. At 3072² Float32 the FFT pair alone fell from
58.18 to 50.09 ms. The strip added 5,898,240 bytes to the 604,485,892
byte replay. Camera setup took 3.94 s before the additional 135 ms
strided setup. Across CPU cases the largest field, phase, flux and
detector discrepancies were 3.09e-7, 6.91e-6 rad, 4.61e-7 and 2.32e-7
for Float32 and below 1.5e-14 each for Float64.

The [CUDA sweep](../benchmarks/results/wp37-cuda.csv) covered 30
cases including the separate full-array replacement. The additional
in-place replacement check was verified on CPU only. Float32 errors
were below 4.55e-7 for field, 9.68e-6 rad for phase, 1.21e-6 for flux
and 1.67e-7 for detector intensity. Float64 errors were below 2.66e-14.

At 512² Float32, full axes beat strided at 88.5 versus 92.4 µs.
At 3072² Float32, native and pruned frames both took about 8 ms with
cooperative waits. Their respective stream medians were 4.42 and
4.08 ms. The final wait overlaps device execution. At 3072² Float64
the fastest full median (axes) was 28.00 ms against 24.01 ms pruned,
with 24.36 and 20.95 ms stream intervals. The 0.026 ms extra setup
would be covered in one frame at those medians, at a cost of
162,791,424 additional bytes. Near ties at multiples of 4 ms do
not resolve payback. No blocking-wait repeat is included.

Keep these strategies in the benchmark. The CPU gain depends on
measured planning and guaranteed entrance support in this fixture.
The CUDA ranking varies with grid and precision and the cooperative
wait obscures small differences. Require a repeat in the target camera
with its actual support contract and synchronization before adoption.
No later drift can reuse this entrance guarantee.

### WP38–40 CPU budget, chopped cameras and independent cases

These are unpaced replays on rtc, starting from clean AOS 75b96bc8 in
`rtc-main/AdaptiveOpticsSim.jl` on `codex/cpu-budget`, registered AOC
0.18.9 (3a48b621) and adaptive-optics-simulations df6460e. The Ryzen 9
9950X3D has eight housekeeping cores on one 32 MiB L3. Select contiguous
subsets of CPUs 8–15. SMT is enabled but the runs exclude siblings 24–31.
Linux 6.12.122 used amd-pstate-epp, powersave governor, performance EPP
and boost. Frequency was dynamic. Other jobs shared the host, including
a CPU test process during part of the chopped run. Results describe
elapsed work under those conditions. They establish no deadline or tail
guarantee. Never widen affinity to run these commands.

Use Julia 1.13.5, Proper 0.4.7, FFTW.jl 1.10.0 with FFTW_jll 3.3.12,
OpenBLAS 0.3.30, KernelAbstractions 0.10.9, AdaptiveOpticsSimPipeWireHIL
0.6.2 and PipeWireAORTC 0.10.0. Julia LTS 1.10.14 is outside package
compatibility. From the AOS root with the simulations checkout adjacent,
create a scratch environment and run one process at a time.

```sh
export JULIA_KA_CPU_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=-1 HIP_VISIBLE_DEVICES=-1
export SIMULATIONS="$(realpath ../adaptive-optics-simulations)"
export PIPEWIREAO_PREFIX="$HOME/.local"
work=$(mktemp -d)
mkdir "$work/ins"
julia --startup-file=no --project="$work/env" -e '
    using Pkg
    Pkg.develop(path=pwd())
    Pkg.add(["AdaptiveOpticsCalibration","FFTW","KernelAbstractions","YAML",
        "Proper","FITSIO","DelimitedFiles","PipeWireAORTC","AdaptiveOpticsSimPipeWireHIL"])'
cpu_replay() {
    n=$1
    script=$2
    shift 2
    taskset -c 8-$((7+n)) julia --startup-file=no -t"$n",0 --gcthreads=1 \
        --project="$work/env" "benchmarks/cpu/$script.jl" "$work/$script$n.csv" "$@"
}
for n in 1 2 4 8; do
    cpu_replay "$n" offline "$work/reference"
    cpu_replay "$n" campaign
done
cpu_replay 4 chopped
cpu_replay 2 observations
```

The [CSV tables](../benchmarks/results/cpu/) use one row per configuration.
A trial includes task launch and join. Wall times are min, median and max
in ms. Process CPU time sums all threads. Allocation and GC columns
are medians per trial. Retained bytes use Julia summarysize on prepared
owners and exclude library internals. Peak RSS is a process high-water
mark including compilation, validation and earlier configurations.
Preparation is one observation and can include compilation. Each series
warms once after correctness checks. Each process has one default Julia
thread per selected core, zero interactive threads and one GC thread.
The default lane limit is one. The bounded runner uses independent
task-owned slots and joins failed siblings before returning. It rejects
zero or oversized limits. There is no package-wide scheduler change.

#### Frozen CAL2 reference

Use a 240² synthetic pupil and four 1024² Float64 graphs for LLOWFS,
both SCC phases and ideal science. The denominator is four images per
batch. Save complex fields and intensities from the original serial
injection path for both OPD signs. Compare every replay, including
reset, with relative field and image tolerances of 1e-9 and flux 1e-10.
Materialize the FFT plans inside the requested planning scope. Preparing
only the graph can leave the first propagation to choose the worker
count after the scope exits. The first exploratory FFT timings with
deferred planning were discarded.

| Cores | Concurrent graphs | Branch median s | Serial graphs with threaded FFTs s |
|---:|---:|---:|---:|
| 1 | 1 | 3.459 | 3.459 |
| 2 | 2 | 1.953 | 2.096 |
| 4 | 4 | 1.203 | 1.416 |
| 8 | 4 | 1.250 | 1.702 |

Each series covers six trials. The four-core graph batch achieved
2.88× serial throughput, comparable to the preliminary 2.68×.
The eight-core FFT alternative used 9.23 CPU seconds and allocated
166 MB per trial. Prefer four independent graphs here. The first
graph setup (5.49–5.68 s) includes compilation. The second, threaded
setup (0.12 s) reuses compiled code and cannot establish lower cold
planning cost. One-minute system load at launch ranged from 1.40
to 2.39 for these processes.

#### Chopped CAL2

The [chopped run](../benchmarks/results/cpu/chopped4.csv) uses one
private three-path owner, without downstream pixel nodes or standalone
observers. The benchmark submits a single shared prefix and publishes
only completed active suffixes after join. Original independent graphs
supply the serial oracle. A branch consumes the same staged pupil until
all workers return. Integration, discontinuities and phase metadata
use AOS. Feedback and pair assembly remain outside this measurement.
A sample straddling a boundary requires both SCC variants. A cancellation
in a suffix must drain the graph and permit reset. Checks compare both
starting phases, repeated and changed pupils, frame order, flux and a
seeded synthetic readout. The optional spots use two windows on the
same SCC frame. No additional propagation or detector is assumed.

One timed sequence includes reset, four two-tick pupil samples, four
LLOWFS frames and two SCC frames, with one phase per four ticks.
Each trial has four prefixes. The current path executes twelve suffixes,
versus eight active suffixes. At most two are independent per ordinary
sample. The concurrent limit of three also admits both phases on a
boundary. The clock ticks are model intervals. The timed callback uses
integrated intensity and optional photometry, excluding the validation
noise and image copies.

| Path | Sequence without spots (s) | With spots (s) | Without spots per SCC interval including two LLOWFS frames (s) |
|---|---:|---:|---:|
| Current coordinated | 8.797 | 8.779 | 4.398 |
| Required only | 6.031 | 6.176 | 3.016 |
| Concurrent required | 4.329 | 4.329 | 2.164 |

Each median covers three trials. The extra photometry is unresolved at
this spread. Without spots, serial selection and concurrent selection
took 6.03 and 6.12 CPU seconds. Task launch, joining and bookkeeping
increased allocation from 278,144 to 355,968 bytes per sequence.
The prepared owner retained about 414 MB. Use the opt-in benchmark
only where skipped products are unobservable. Public graph products,
arbitrary sampling callbacks, device capture and controller state
are outside this experiment.

#### Independent calibration and trajectory cases

[Campaign replay](../benchmarks/cpu/campaign.jl) uses 16 signed 10 nm
actuator probes on a 128² Gaussian mirror plus a repeat of the first
case. Each case keeps both exposures of its frozen phase screen on
one lane. The optical proxy is a unit-amplitude square entrance with
a normalized Fourier intensity at 1.55 µm. Save its differential response.
Independently replay eight ordered direct OPD measurements with
one-pixel shifts of a seeded random screen, 0.1 nm RMS synthetic read
noise and one-step command delay. This is a synthetic sequence for
checking state isolation. It does not fit a physical controller to the
focal intensities. Both mirror requests and realized commands are
checked. Only the AOC weighted fit is shared across workers.

A single writer renames complete serialized batches in input order.
Use a fresh directory per campaign, or resume the same fixture with
the same width. Batch IDs and job parameters must match. A failed
second exposure leaves no incomplete record. Checks cover baseline
restoration, rejection of aliased solve storage, changed inputs,
duplicate seeds, reversed work assignment and a one-case tail.
Every derivative, estimate, command and residual matches the serial
case sequence exactly.

| Cores | Campaign median ms | Cases/s | Max ms | Team MB |
|---:|---:|---:|---:|---:|
| 1 | 35.41 | 480 | 35.85 | 1.36 |
| 2 | 21.85 | 778 | 22.44 | 2.45 |
| 4 | 13.81 | 1231 | 75.87 | 4.63 |
| 8 | 13.01 | 1307 | 74.61 | 8.98 |

All five trials include new preparation, acquisition, solving, file
writes and temporary directory removal. The separate first setup
observation includes compilation and must not be added again. A lane
retained 1,088,928 bytes and one warmed case allocated 4,876,488 bytes.
Their sum bounds the lane's Julia data during one trial excluding shared
factors, the writer, task overhead and library scratch. The runner checks
a 256 MiB retained lane budget before building the remaining workers.
Process peak RSS rose from 851 to 935 MB including serial validation.
Four lanes give most of the observed throughput improvement. Eight
improved the median slightly at higher CPU cost. The long four- and
eight-lane trials preclude latency guarantees.

#### Cross-checks on identical inputs

The [observation checks](../benchmarks/cpu/observations.jl) add a
sinusoidal OPD at 12 cycles across the pupil. Both ±12 λ/D windows
lie outside a ±6 λ/D control crop and inside the full detector.
Window flux exceeded the grating-off control by a factor above 7400
in both phases. Centroids were within 0.037 λ/D of prediction. Across
the interrupted eight-sample sequence the coordinated graph executed
eight prefixes and 24 suffixes for ten publications. Required-only
execution counted eight prefixes and 17 suffixes including one crossing.
A generation change resets the graph sequence, so count each increment
before comparing totals.

At a fixed two-core budget, compare the same two frozen pupils and the
same four private graph owners. Each case needs LLOWFS and fringed SCC.
Over five trials, [independent cases](../benchmarks/results/cpu/observations2.csv)
took 2.027 s per two cases versus 2.224 s distributing the projections
within each case, with about 4.01 process CPU seconds either way.
Prefer distributing cases when both are available. For a single evolving
trajectory only independent optical work within each step is eligible.

### WP42 sensor and atmosphere replay

Use `cpu_replay 4 sensors` in the WP38 environment. This [CPU experiment](../benchmarks/cpu/sensors.jl)
uses Float32 on four physical cores. Compare [seven warmed trials](../benchmarks/results/cpu/sensors4.csv)
for one 64² pupil with one screen, one star and three modulation points,
then 128² with five screens, three stars and seven points. Each star
reads the same synthetic seeded screens with its own shift. Advect
them at indexed offsets with periodic bilinear interpolation and sum
in layer order. Each source owns its pupil, focal field, plans and
image. Source irradiances are proportional to 1, 2 and 3. Reduce in
that order before one indexed synthetic readout. Check exact OPD, image
and detector values for ticks 1, 2 and 1 after an injected task failure.
This tests replay of a prescribed sky. It does not parallelize time
steps, update atmospheric RNG state or change delayed graph links.

The group renderer in `src/wfs/grouped.jl` can reuse a single 2D staging
buffer. Even distinct stack slices can share renderer scratch. Neither
is safe to schedule directly. The experiment gives each active source
an independent owner. The modulation comparison instead reuses one
private Pyramid workspace per lane and stores each point separately
for an ordered sum. This repeats phase preparation. The larger fixture
retains 26.92 MB including all alternatives. The small one retains
3.60 MB. The upper bounds are four simultaneous layer writes per
source, three source workspaces, four point workspaces and seven point
outputs. Use only one distribution strategy per frame.

| 128² method | Median ms | Process CPU ms | Frames/s | Allocated bytes |
|---|---:|---:|---:|---:|
| Serial | 5.292 | 5.292 | 189 | 448 |
| Layers | 4.972 | 6.838 | 201 | 12256 |
| Sources | 1.849 | 5.562 | 541 | 2080 |
| Modulation | 2.996 | 7.984 | 334 | 8224 |

One star spent 0.303 ms on the sky and 1.374 ms rendering. Prioritize
independent sources for this workload. The small serial frame took
0.171 ms versus 0.158 ms with partitioned modulation. The small
difference and additional storage do not support changing defaults.

At both WP34 samplings compare production Shack–Hartmann acquisition,
one full trial batch and four disjoint 64-lenslet batches including
both copies. Keep optical zeros and full detector order for inactive
lenslets. Verify opposite OPD signs, flux and every pixel within 5e-5
relative norm. With eight pixels the production median was 147 µs
versus 224 µs partitioned. At 22 pixels the corresponding medians
were 1.839 and 1.825 ms. Partitioning cost 9888 allocated bytes per
frame and nearly doubled CPU time at the larger size. Keep the existing
production path and use the benchmark only for these independent trials.

### WP41 CPU FFT plans and optical trains

[Run the instrument and transform driver](../benchmarks/cpu/fft.jl)
in the WP38 environment with each core count in a separate process.
First collect the one-worker references in an empty directory. Repeat
in fresh processes without the preceding isolated layout trials to
detect sensitivity to planning history. Use `--compiled-modules=existing`
and `--pkgimages=existing` after instantiating the environment.

```sh
for n in 1 2 4 8; do
    cpu_replay "$n" fft "$work/ins"
done
for n in 1 2 4 8; do
    taskset -c 8-$((7+n)) julia --startup-file=no -t"$n",0 --gcthreads=1 \
        --compiled-modules=existing --pkgimages=existing --project="$work/env" \
        benchmarks/cpu/fft.jl "$work/fft-cold$n.csv" "$work/ins" cold
done
```

The checked-in files are `fftN.csv` and `fft-coldN.csv` in [the CPU tables](../benchmarks/results/cpu/).
Cold here means a process without the preliminary layout sweep. It
still runs SPIDERS before GPI2. AOS at 75b96bc8 and Proper 0.4.7
(tree 01b912a8) use the WP38 planning helper. Verify FFTW returns to
one worker after each preparation. Every train gets a fresh workspace.

The historical fitted SPIDERS bindings were absent from the simulations
checkout. Use its nominal `spiders/simulation/definition-proper.yaml`
LLOWFS camera with a 102² entrance and 1024² propagation. GPI2 uses
`optical-reference` with the 480² science relay. Save the atmospheric
screens and serial complex fields and products for steps one and nine,
then check step one again after reset. The field and intensity relative
norm limits are 5e-4 and the flux limit is 5e-5. The seven measured steps
exclude setup, validation and the first two steps. See the frozen CAL2
comparison above for opposite input signs and concurrent execution.

For each precision and size the isolated forward transforms compare
dense storage and an extra 24 rows per column with ESTIMATE and MEASURE.
All include staging. Padding pays two additional copies. The Float64
padded case is experimental. Compare with a serial ComplexF64 FFT
within 100 machine epsilons of the working precision. Record separate
plan construction and 17 warmed executions. Reported storage includes
input, output and any padded backing array. Planner scratch and internal
FFTW storage are outside this count.

At one worker, 1024² Float32 estimated dense took 34.99 ms, estimated
padded 3.61 ms and measured dense 1.87 ms. The latter cost 312 ms to
prepare and would amortize over estimated dense in about ten transforms
at these medians. At 480² estimated dense already beat estimated padded
(0.91 vs 1.09 ms). Measured dense took 0.425 ms with 272 ms setup.
At four workers measured dense took 0.576 and 0.128 ms at 1024² and
480² respectively. These single observations of setup include possible
compilation and wisdom reuse. Do not project an isolated forward saving
onto a sequence of optical operations.

The selected SPIDERS plan was padded only in the one-worker process
without the preliminary layout sweep. GPI2 always used dense storage.
The padding guard in Proper compares both printed plan signatures.
Planning history changed the observed selection. This experiment
does not isolate padding from decomposition, wisdom or alignment.
[Proper issue 4](https://github.com/DarrylGamroth/Proper.jl/issues/4)
tracks diagnostics and a regression for that distinction. No change
to upstream interfaces was required to run the comparisons.

| FFT workers | SPIDERS fresh ms | SPIDERS after sweep ms | GPI2 fresh ms | GPI2 after sweep ms |
|---:|---:|---:|---:|---:|
| 1 | 88.04 | 237.63 | 125.41 | 113.57 |
| 2 | 348.32 | 139.28 | 76.35 | 71.61 |
| 4 | 184.47 | 81.14 | 53.23 | 48.87 |
| 8 | 198.44 | 56.17 | 39.94 | 38.83 |

Keep the one-worker default for fresh SPIDERS and evaluate threaded
FFTs for GPI2 when latency matters. The eight-worker fresh GPI2
frame used 186 ms of CPU time and allocated 568,320 bytes versus
125 ms and zero bytes serially. For four independent CAL2 graphs the
four-way outer team still beat four FFT workers at equal core count.
These fixture-specific results do not justify a global policy.

### WP43 CPU intensity and complete Fourier frames

Use [the image replay](../benchmarks/cpu/intensity.jl) with the WP38
environment on the same housekeeping cores. Julia 1.13.5 used LLVM
20.1.8, FFTW.jl 1.10.0 and FFTW runtime 3.3.11. Retain one FFT and BLAS
worker. Select only the process-local JIT target. Native is znver5.
The comparison target znver3 supports AVX2. Library dispatch is separate.
Each process runs 31 warmed trials per configuration. Raw timings are in
[the CPU tables](../benchmarks/results/cpu/) under `intensity-*`.

```sh
for n in 1 4; do
    for cpu in native znver3; do
        taskset -c 8-$((7+n)) julia --startup-file=no --project="$work/env" \
            --compiled-modules=existing --pkgimages=existing -t"$n",0 --gcthreads=1 \
            -C"$cpu" benchmarks/cpu/intensity.jl "$work/intensity-$cpu$n.csv"
    done
done
```

The camera stages a masked complex entrance, executes an in-place FFT
and converts the scaled amplitude to intensity. Compare with an
independent Float64 component-wise intensity equation and the incident
energy. Test changed signs, 127² tails, strided output, rejected overlap
at the replay boundary and a poisoned destination. Test relative
intensity and flux within 100 machine epsilons. A 512² frame exercises
a different FFT layout. The four-core test processes four independent
frames and includes task submission and join.

For concrete Matrix inputs the scalar CPU `_intensity_async!` broadcast
generated LLVM vectors of 16 floats or 8 doubles. Native assembly
included `vmulps zmm7, zmm0, zmm8` and `vmulpd zmm7, zmm0, zmm8`.
The comparison showed YMM and narrower instructions. The 127² FFT
used Bluestein and the 512² plans used AVX2 codelets on this host.
Use `FFTW.sprint_plan` and follow the registration pointers with
`objdump -M intel -d` on the FFTW_jll shared libraries. Float32
`fftwf_codelet_q1fv_8_avx2` registered a routine containing
`vaddps ymm1, ymm0, ymm2`. Float64 `fftw_codelet_n2fv_32_avx2`
registered one with `vsubpd ymm8, ymm2, ymm0`. This identifies emitted
code. No retired-instruction, bandwidth or fixed-clock counters were
collected. Intensity reads two components and writes one scalar per
pixel with no special alignment guarantee.

| 512² median | Native Float32 | znver3 Float32 | Native Float64 | znver3 Float64 |
|---|---:|---:|---:|---:|
| Intensity µs | 23.05 | 26.51 | 41.42 | 54.27 |
| One frame ms | 6.493 | 6.562 | 4.646 | 4.663 |
| Four concurrent frames ms | 6.698 | 6.511 | 5.948 | 5.001 |

The single-worker actions allocated zero warmed bytes. Four independent
tasks added 1952 bytes per batch. The isolated intensity reduction did
not translate into a consistent full-frame advantage. In particular the
four-frame Float64 median increased on the native target. These runs
cannot assign that variation to vector width. Keep the existing portable
implementation and target selection. See the [paired AOC study](https://github.com/DarrylGamroth/AdaptiveOpticsCalibration/issues/12)
for masked grid products and complete solves.

For portable correctness on rtc CPU 12, run the same Julia executable
under Debian QEMU user 10.0.13 with `-cpu Haswell-v4` and the same
environment. Pass `--startup-file=no --compiled-modules=existing --pkgimages=existing -Cgeneric -t1,0 --gcthreads=1 --compile=min -O0`
to Julia and `benchmarks/cpu/intensity.jl output.csv check` as the
script and arguments. Julia reported haswell and both precisions passed
on 13². Random123 warned that its optional accelerated generators were
unavailable. This replay uses Xoshiro. No emulator timing or physical
non-AVX-512 performance claim follows.

### CPU qualification of calibration representations

These opt-in simulations use metres of optical path difference (OPD) and
direct, noisy OPD observations. They test representation choices before
feedback or instrument integration. They do not establish physical mirror
accuracy. Use one Julia thread, one BLAS worker and one FFT worker.

For WP36 select the smallest retained correction whose validation OPD
error is at most 3%, command error at most 8% and inverse noise gain at
most 1.25 times the nominal gain. Freeze that choice before evaluating
fresh combinations, changed registration and opposite signs. Report a
failure if even the fully calibrated dense candidate misses a bound.
For WP44 require relative command and pupil OPD errors below 5%, relative
noise gain within 10% of dense, protected and flat leakage below 1e-5,
and a storage saving. Reject a candidate if residual RMS increases by over
5% or either annular halo mean increases by over 10% on either trajectory.
These illustrative limits are fixed for the simulation, with no automatic
change to instrument policy.

Use paired checkouts of this repository and AdaptiveOpticsCalibration
(AOC). The registered 0.18.9 predates separable inverse fitting. From
the AOS root with AOC in a sibling directory, run each script separately.

```sh
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1
export CUDA_VISIBLE_DEVICES=-1 HIP_VISIBLE_DEVICES=-1
taskset -c 8 julia --startup-file=no --project="$work" -e '
    using Pkg
    Pkg.add("FFTW")
    Pkg.develop([PackageSpec(path=pwd()), PackageSpec(path="../AdaptiveOpticsCalibration")])'
for script in corrections inverse; do
    taskset -c 8 julia --startup-file=no -t1,0 --gcthreads=1 --project="$work" \
        --compiled-modules=existing --pkgimages=existing \
        "benchmarks/cpu/$script.jl" "$work/$script.csv"
done
```

The [correction](../benchmarks/results/cpu/corrections.csv) and
[inverse](../benchmarks/results/cpu/inverse.csv) tables use Julia 1.13.5
on rtc (Ryzen 9 9950X3D), CPU 8, AOS base 43a3b464 and AOC bd110a4. Each profile times 31 warmed serial vector applications
with private scratch. Setup is a separate single sample after warmup.
Storage includes borrowed factors. Dense sizes count coefficient payload.
Reported bytes exclude calibration inputs and cold fitting intermediates.
There are no device transfers. Clocks vary, so use the timing ranges when
estimating the benefit of reuse. No CUDA or physical data are included.

#### WP36 empirical correction

[The fixture](../benchmarks/cpu/corrections.jl) samples Gaussian influence
columns at 16² pupil points. At severity s, vary actuator gains by 0.08s
RMS, set two gains to 1−s and 1−0.7s, attenuate the boundary by 0.12s,
increase width by 0.12s relative, shift x by 0.03s and mix neighbours
along each actuator row with coefficient 0.04s. Start from 16 orthogonal
50 nm calibration vectors. The full excitation rank stays fixed. Fit
residual ranks 0, 1, 4, 8 and 16 with AOC, with and without a sparse
correction on each actuator's 12 largest nominal samples. The rank is the
number of input directions supplied after residual SVD. Also test a
complete dense identification. There is no noise in calibration.

Use 24 independent 30 nm RMS command combinations for selection, then 24
new combinations for evaluation. Apply three independent 0.2 nm RMS read
noise draws to the same final commands and repeat with 0.08 extra x shift.
The drift cases share inputs and noise. OPD and recovered command errors
are relative Frobenius norms. Bias is mean signed OPD prediction error in
metres. Gain compares pseudoinverse response norms on the same noise.
The final noisy error includes the plant response. The inverse uses a
relative cutoff of 1e-4. Validation and setup repeat in the CSV for each
final condition. They are single observations per candidate and fixture.

Both seeds (36, 136) and precisions select the nominal map at zero
severity. At 0.25 the smallest passing model adds eight directions,
with final OPD error 1.63–1.94% and command error 5.20–5.88%. At 0.6
Float32 favours dense storage and Float64 favours the sparse plus rank-eight
fit. Sparse indices cost the same bytes at both precisions. At 1 no
candidate qualifies. Extra registration drift alone takes the selected
models above 20% OPD error. Two seeds do not establish a population bound.

Folding materializes the fitted action on identity columns. For Float32 at
0.25, the 10,512-byte rank-eight action took 0.24 µs versus 0.07 µs
for its 16,384-byte folded equivalent. Recovering the 8.2–8.6 µs folding
cost takes about 49–51 uses at these medians, excluding the common fit.
Keep representation choice explicit when setup, memory and reuse disagree.

#### WP44 calibrated inverse

[The replay](../benchmarks/cpu/inverse.jl) registers four interleaved
subgrids on a 24² pupil, with 88 sites in each channel and 32 active
outputs on a 6² mirror. Remove the measurement mean and invert at relative
cutoff 1e-4. Protect two actuator coordinate moments and the constant flat.
The dense row uses zero counts. Sweep per-channel rank 1 or 3, zero or
eight sparse entries per output, and 0, 4 or 16 extra modes. Run bare
and weighted fits. The latter use the Gram matrix of the centred pupil
influence divided by sample count and the channel noise scales. Check the
factored application against its column expansion. Compare 32 independent
disturbances and 32 noise columns per seed against the calibrated inverse.
Report flat and projected differences normalized by both operand norms.

Each paired trajectory has 48 steps with an AR(1) disturbance (0.92 memory,
18 nm innovations), independent read noise (0.5, 1, 1.5 and 2 nm RMS by channel), a one-step update with gain 0.4 and
symmetric stroke limits of 300 nm (seed 711) or 35 nm (712). These are
synthetic stress tests. Report clipped actuator updates, pooled residual
pupil RMS in metres and mean PSF intensity at radii [2,4) and [4,8) in
FFT pixels at 1.55 µm, normalized by the unaberrated peak. The halo
includes diffraction. Use matching precision and seed for comparisons.

**Retain dense on this fixture.** The smallest observed command and OPD
errors across compressed cases were 20.2% and 10.8%. The best observed Float32 OPD error fell from 16.5%
bare to 10.8% weighted at counts (1, 8, 16). All preserved the
flat and moments within 1.5e-8. Zero allocations in warmed application
and some smaller coefficient sets cannot compensate for the prediction
error. Dense Float32 took 0.27 µs versus 0.79–2.07 µs factored.
The [external four-channel study](https://github.com/DarrylGamroth/AdaptiveOpticsCalibration/blob/063f026/docs/SEPARABLE.md#four-channel-validation)
used a different 1,412 × 11,104 inverse and 28 protected moments. Its
SPECULA check compared the same expanded coefficients on one input.
The reported 17.61–22.20% matrix approximation errors are a separate
comparison to dense. This simulation tests neither the original instrument
nor its on-sky stability.

#### WP35 signed spatial acquisition

Use the same paired environment for the spatial probe replay. Prepare AOC
panels separately and route them through the same signed acquisition and
restoration code as the complete command matrix. Require equality of
prescribed and realized commands at every exposure. Use independently
sampled influence columns and a batch SVD for held-out comparison.

From AOS 92c0df81 plus this replay with AOC 7d05fe3, run the following
in the paired environment described above. The panel keyword belongs to
AOC. AOS keeps its ordinary public acquisition call unchanged.

```sh
taskset -c 8 julia --startup-file=no -t1,0 --gcthreads=1 --project="$work" \
    --compiled-modules=existing --pkgimages=existing benchmarks/cpu/spatial.jl
```

On rtc with Julia 1.13.5, CPU Float32 and Float64, an 8 × 8 mirror on a
24² pupil received eight 20 nm sine/cosine probes, each with both signs.
A repeated frequency left rank six. The measurement multiplies each sample
by a known gain. Both one-row and 13-row panels recovered the held-out
response for either sign to relative error below 1.7e-7 and 3.5e-16 in
the respective precisions. All 472 checks passed, including interruption
on exposure four and rejection of a 2 nm stroke limit before measurement.
Each exit restored the original 1 nm commands, realized values and OPD.
See [AOC storage and timings](https://github.com/DarrylGamroth/AdaptiveOpticsCalibration/blob/7d05fe3/DESIGN.md#wp35-spatial-command-storage)
for larger synthetic campaigns. These results cover simulated CPU acquisition.

### CUDA FFT compilation cache

The CUDA driver normally caches compiled binaries. Keep it enabled for
repeated runs. Set `CUDA_CACHE_PATH` before starting Julia to choose a
writable persistent directory on the host. This does not serialize plan
handles, workspaces or graph bindings. The [cuFFT manual](https://docs.nvidia.com/cuda/cufft/index.html)
describes the JIT cache and the limits of its FFTW compatibility interface.
For [rocFFT](https://rocm.docs.amd.com/projects/rocFFT/en/latest/how-to/runtime-compilation.html),
`ROCFFT_RTC_CACHE_PATH` names a writable **file**. Only CUDA was exercised
in this series.

Run [the cache probe](../benchmarks/cuda/compiler_cache.jl) in a Julia
environment with this checkout and CUDA. Each invocation needs a fresh
process. Never empty the deployment cache for a measurement.

```bash
export CUDA_VISIBLE_DEVICES=0 JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
for i in 1 2 3; do
    export CUDA_CACHE_PATH="$work/cache$i"
    mkdir "$CUDA_CACHE_PATH"
    modes="off empty warm"
    if [ "$i" = 2 ]; then modes="empty warm off"; fi
    for mode in $modes; do
        if [ "$mode" = off ]; then export CUDA_CACHE_DISABLE=1; else export CUDA_CACHE_DISABLE=0; fi
        taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" \
            benchmarks/cuda/compiler_cache.jl "$mode"
        du -sb "$CUDA_CACHE_PATH"
    done
done
unset CUDA_CACHE_DISABLE CUDA_CACHE_PATH
```

On 2026-12-21 rtc used a Ryzen 9 9950X3D, one Julia 1.13.5 worker on
CPUs 8–15, RTX 3080 10 GiB, driver 620.70.10, CUDA.jl 6.6.0, runtime
13.5 and cuFFT 12.5.0. AOS started at 552e076e with AOC 7d05fe3 and
Proper 69a3c15. Input transfer and context creation precede setup. Setup
includes the first prepared forward and normalized inverse cuFFT plans,
work areas and any Julia compilation in that call. The first synchronized
execution also includes specialization. Each process then measures 31
synchronized in-place round trips on one 640² ComplexF32 field.

| Cache | Median setup ms (range) | First execution ms | Warm median µs |
| --- | ---: | ---: | ---: |
| off | 324.69 (320.96–331.67) | 888.68 | 46.30 |
| empty | 288.84 (287.96–289.51) | 884.14 | 46.42 |
| warm | 254.10 (254.04–255.54) | 883.37 | 46.44 |

The [nine process results](../benchmarks/results/cuda-compiler-cache.csv)
show about 35 ms lower median setup with a populated cache than an empty
one. The isolated directory reached 33,480 bytes. It may contain binaries
from other CUDA operations in the same process. The relative field error
after 32 round trips was 9.23 × 10⁻⁶ in every run. Warm medians were close.
This experiment does not isolate cuFFT compilation from other startup work
or establish a steady-state benefit.

### CUDA Fresnel strategy selection

[The replay](../benchmarks/cuda/fft_tuning.jl) prepares a captured graph
with one 45 m drift at 800 nm and 3 mm sampling. Use the compilation
cache experiment's environment with the usual driver cache enabled.
Run `taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" benchmarks/cuda/fft_tuning.jl`
in three fresh processes. Prepare the default before tuning at each grid.
Each branch has its own graph. Check a seeded complex field against CPU
propagation, reset, replay, then time 31 individually synchronized steps.

The [process results](../benchmarks/results/cuda-fft-tuning.csv) include
setup with compilation and capture. The first shape for each precision
and the first use of a new work area type can include substantial
compilation. Avoid interpreting the setup difference as pure search time.
FFT bytes count explicit cuFFT work areas and the transposed spectrum.
No other GPU application was present at launch. Unrelated CPU work was
active during this series. Compare the range across runs before drawing
conclusions from small differences.

On the RTX 3080 all three trials chose native execution for ComplexF32
at 64, 480, 512, 640 and 1024 samples per side. ComplexF64 chose native
at 480, 512 and 1024. For the remaining two ComplexF64 cases, the
following medians are over three per-process medians, in microseconds.

| Grid | Default | Transposed | Default / transposed FFT bytes |
| --- | ---: | ---: | ---: |
| 64² | 50.31 (50.28–51.17) | 32.66 (32.53–33.47) | 0 / 65,536 |
| 640² | 502.17 (501.73–502.98) | 492.51 (492.27–493.20) | 13,107,200 / 6,553,600 |

Maximum relative field error was 4.31 × 10⁻⁷ or less. Every warmed
graph step checked for zero host and device allocations. The search
cost and temporary storage are incurred during preparation even when
native wins. Keep the default for short runs or limited memory.

### Persistent CUDA layout choices

Follow the preceding replay's environment and use a new local directory.
Each pair starts two fresh Julia processes. The first measures and
publishes a choice for each shape. The second checks the file and builds
new graphs. The benchmark checks that every first visit adds a choice,
every repeated visit skips search, and the result still agrees with CPU
propagation after reset. Compare the layout column across runs.

```bash
work=$(mktemp -d)
for i in 1 2 3; do
    for mode in save hit; do
        taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" \
            benchmarks/cuda/fft_tuning.jl "$mode" "$work/choices$i" > "$work/$mode$i.csv"
    done
    diff <(cut -d, -f2-4 "$work/save$i.csv") <(cut -d, -f2-4 "$work/hit$i.csv")
done
```

[Measurements](../benchmarks/results/cuda-fft-reuse.csv) include file
access, compilation in the timed region, graph preparation and capture.
Each cache held ten entries. All 30 fresh-reader cases reproduced the
saved layout, with zero Julia and CUDA allocations per warmed graph
step. Measurements were on tmpfs under varying background CPU load.

| Setup of captured graph | First save ms | Hit ms |
| --- | ---: | ---: |
| 1024² ComplexF32 | 7.09 (6.97–7.58) | 2.73 (2.30–5.69) |
| 1024² ComplexF64 | 31.87 (28.79–41.97) | 4.79 (3.26–8.33) |
| 480² ComplexF64 | 171 (90–179) | 1,091 (979–1,123) |

Each entry gives the median and range over three fresh processes. The
last row is a regression at the first ComplexF64 native layout after
an axis layout. This experiment does not isolate the cause. The first
64² setup in each precision took seconds in both modes. Across all ten
graphs the sum of setup times ranged from 19.9 to 29.6 s on save and
18.2 to 26.2 s on hit. These figures include Julia specialization and
capture. Avoid extrapolating any single row to application startup.
The concrete benefit is skipping repeated candidate evaluation and
avoiding the unused candidate's workspace. This preserves the selected
execution strategy. It does not guarantee faster graph steps.

#### First native CUDA Fresnel graph after an axis choice

The [follow-up to #405](../benchmarks/results/cuda-fft-first-use.csv)
uses the same environment and paired command above. Compare the CUDA
extension at `4679dede` with the precompiled version using the same
benchmark for both. The replay measurement now specializes on the
selected graph and warms it before checking allocations. Setup still
includes compilation, file access and capture. Package loading and
package precompilation are outside the timer.

Use a file where ComplexF64 chose axes at 64 and native at 480 and 512.
Run these extra controls in separate processes. Read the setup and Julia
compilation times on stderr alongside the layout column on stdout.

```bash
for control in order prime; do
    taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" \
        --trace-compile=stderr --trace-compile-timing benchmarks/cuda/fft_tuning.jl \
        hit "$work/choices1" "$control" 2>"$work/$control.trace"
done
```

On save, the 64² search runs both strategies. A reader builds only
the chosen axis strategy. That leaves the first native 2-D plan and
its enqueue path to specialize when a later graph needs them. Moving 512² ahead
of 480² moved the baseline delay to 512² (513 ms including 493 ms
compilation). The next 480² took 1.95 ms and the repeated 512² took
0.88 ms. With precompilation these times were 112, 1.90 and 1.02 ms.
A separate untraced run also saw a 518 ms first 512² setup after
precompilation. The change gives no upper bound on latency.

The `prime` control instead made native calls on separate 64² arrays
after the axis hit. Baseline construction and first enqueue took 185
and 263 ms, versus 29 and 19 ms after precompilation. In both cases
the second enqueue took about 60 µs and 480² setup took 63 ms.
The control moves work outside setup solely to identify its cost.

The CUDA extension precompiles host calls for both complex precisions,
including the dense native enqueue signature observed here with no
cuFFT work area. It creates no GPU resources during precompilation.
Other workspace types and graph bindings can still compile on first
use. The extension's local package image grew from about 0.36 to 6.4 MB.

| Setup | Baseline | Precompiled |
| --- | ---: | ---: |
| 480² ComplexF64 save, ms | 64.4 (63.5–64.6) | 63.7 (63.7–64.2) |
| 480² ComplexF64 hit, ms | 439.3 (438.4–440.1) | 91.5 (90.5–302.9) |
| Ten saves, s | 12.69 (12.68–12.71) | 10.22 (10.20–10.22) |
| Ten hits, s | 10.86 (10.83–10.93) | 8.40 (8.39–8.62) |

Each entry is the median and range across three fresh processes.
The median 480² hit still took 28 ms longer than a save. The slowest
hit allocated 24.2 MB during setup versus 7.9 MB for each of the other
two. The cause of that variation remains unresolved. Warm 480² reader
medians were 272.37 µs on both revisions with relative field error
6.4 × 10⁻¹⁶. All 60 reads matched the saved choices. All 120 cases
passed CPU agreement, capture, reset and zero warmed host and device
allocation checks.

#### CUDA FFT cleanup and first-use variability

For [#407](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/407)
repeat the preceding protocol with the same benchmark on both revisions.
Use the extension at `683a1494` as baseline. The three extra controls
require the 64² axis choice followed by native 480² and 512².

```bash
for control in retain release split; do
    taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" \
        --trace-compile=stderr --trace-compile-timing benchmarks/cuda/fft_tuning.jl \
        hit "$work/choices1" "$control" 2>"$work/$control.trace"
done
```

The lifetime controls stage the 480² input while holding the previous
graph. Both request a full collection before starting the setup timer.
Only `release` drops the reference before collection. CUDA.jl 6.6.0
queues resource cleanup from finalizers and can drain the queue when
acquiring another plan. The baseline release trace showed compilation
of graph destruction, cuFFT plan cleanup and handle return. The
extension now requests host precompilation of these calls, inverse
plan preparation, axis execution and handle key comparison and hashing. Its local
compiled image grew from 6.4 to 9.5 MB. Production collection and
resource lifetimes are unchanged.

| Traced 480² hit, ms (Julia compilation within setup) | Baseline | Updated |
| --- | ---: | ---: |
| Retain 64² graph | 110.6 (89.5) | 95.4 (74.9) |
| Release 64² graph | 481.0 (460.3) | 121.2 (100.2) |

Each cell is one fresh process with zero GC time **inside** setup.
This reproduces a source of variability. Historical outliers without
traces cannot be attributed individually.

The usual hit penalty has a second cause. A save runs the native trial
at 64² even when the axis layout wins. A hit skips it. The `split`
control times the first native calls on independent 64² storage before
the 480² hit. Plan construction fell from 29.0 to 13.8 ms. The first
native transfer multiplication still took 21.3 ms (2.6 ms reported as
Julia compilation), then 0.011 ms on repeat. The axis path uses a
transposed transfer instead of the native matrix argument. The first
forward and inverse calls took 1.84 and 0.07 ms after the change.
With these calls primed, 480² setup took 61.9 ms. These synchronized
diagnostic calls have their own dispatch overhead and do not add
directly to the mixed-precision sweep below.

[Untraced sweep](../benchmarks/results/cuda-fft-lifetime.csv), medians
and ranges across three fresh processes per mode and revision on the
RTX 3080. No forced collections or priming. As above, setup excludes
package generation and loading.

| Setup | Baseline | Updated |
| --- | ---: | ---: |
| 480² ComplexF64 save, ms | 64.1 (63.3–64.5) | 64.5 (63.7–64.7) |
| 480² ComplexF64 hit, ms | 90.3 (90.1–91.5) | 82.8 (82.6–83.6) |
| Ten saves, s | 10.19 (10.19–10.22) | 9.13 (9.11–9.14) |
| Ten hits, s | 8.40 (8.40–8.43) | 7.67 (7.65–7.69) |

The 18.4 ms residual hit penalty is consistent with first use of the
native multiplication path. These measurements do not separate device
code loading from other launch costs or establish a latency bound.
All 60 reads matched saved choices. All 120 cases passed CPU
agreement, capture, reset and zero warmed allocation checks. At 480²
the median warmed ComplexF64 reader took 272.2 µs before and 272.5 µs
after, with relative field error 6.4 × 10⁻¹⁶.

#### Sharing the CUDA transfer multiplication across FFT layouts

[Issue #409](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/409)
isolated the first multiplication after the 64² ComplexF64 axis hit.
Use the preceding RTX 3080 environment and paired save/read procedure
with the same benchmark on both revisions. Create a fresh choices file
for each pair. The shared kernel uses the `fresnel-pair-v2` key, so a
previously saved v1 choice incurs a new search on first use.

Run this control in a separate process with a 64² axis and 480² native
choice. Check the layout on stdout and synchronized call times on stderr.

```bash
taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" \
    benchmarks/cuda/fft_tuning.jl hit "$work/choices1" transfer
```

The control changes the grid while keeping the transposed orientation,
then switches orientation on the same buffers. It resets the input and
checks asymmetric complex weights against CPU multiplication each time.
Each column comes from one fresh process. Each row times a synchronized call.
Dynamic dispatch and first-use compilation are included.

| 480² ComplexF64 multiplication | Baseline b78a81bd | Shared kernel |
| --- | ---: | ---: |
| First transposed call after 64² | 1.91 ms | 1.95 ms |
| First native call | 22.64 ms | 2.62 ms |
| Repeated native call | 37 µs | 32 µs |

The old launch specialized separately on a matrix and a transpose
wrapper. A save already tried both at 64². A reader first encountered
the native specialization at 480². Both CUDA layouts now pass a dense
matrix and a uniform Boolean to the same kernel. The transposed
spectrum still reads H[j, i] without conjugation. The control isolates
the extra first use without separating compiler, driver and device
loading costs.

The extension also precompiles the host layout selection entry point for
both precisions. A separate first-graph trace showed about 2 s compiling
the binding call that selects the layout. In a single intermediate run
with shared indexing alone, the first ComplexF32 hit took 4.37 s.
With the extra precompile request that step took about 1.94 s. The
extension's compiled image grew from 9.5 to 19.6 MB. No GPU access is
needed to generate it.

[Ordinary sweeps](../benchmarks/results/cuda-fft-transfer.csv) give
medians and ranges across three fresh processes per mode and revision.
Setup includes capture and excludes package generation and loading.

| Setup | Baseline | Shared kernel and host precompilation |
| --- | ---: | ---: |
| 480² ComplexF64 save, ms | 63.2 (63.0–63.8) | 59.5 (58.7–59.7) |
| 480² ComplexF64 hit, ms | 82.6 (82.6–85.0) | 57.6 (57.3–57.9) |
| Ten saves, s | 9.093 (9.071–9.099) | 3.926 (3.925–3.927) |
| Ten hits, s | 7.625 (7.620–7.640) | 2.933 (2.927–2.934) |

All 60 reads reproduced saved layouts. All 120 cases passed CPU agreement,
capture, reset and zero warmed host and device allocation checks. The
480² ComplexF64 warmed reader median was 272.17 µs before and 272.37 µs
after, with relative field error 6.4 × 10⁻¹⁶. Across all ten cases the
change in warmed reader medians was under 0.6% in magnitude. These
measurements demonstrate setup savings for this sequence. They do not
establish a bound on first-use latency.

#### Standalone CUDA plane transforms

For [#411](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/411)
run `taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" benchmarks/cuda/plane_fft.jl`
in the CUDA environment above with FFTW available. The [36 cases](../benchmarks/results/cuda-plane-fft.csv)
compare a native plan, contiguous axis plans with both transposes and
a freshly prepared cache hit. Each median covers 31 synchronized CUDA
graph replays including restoration of the same complex input by a
device copy. FFT bytes count retained work areas and transposed storage.
Each capture checks the result against FFTW and checks zero device
allocation on replay. Setup and tuning are outside the timer.

| ComplexF64 forward | Native µs | Axes µs | Hit µs |
| --- | ---: | ---: | ---: |
| 64 × 64 | 27.10 | 19.12 | 19.08 |
| 64 × 64 × 4 | 26.39 | 19.40 | 19.41 |
| 64 × 64 × 16 | 31.04 | 29.19 | 31.09 |
| 256 × 256 × 4 | 104.34 | 121.79 | 104.18 |

All ComplexF32 cases selected native. The tuner alternates seven CUDA
event samples per candidate on the current stream. A captured replay
can rank close candidates differently, as at 64 × 64 × 16. These timings
apply to this RTX 3080 and include no full sensor or instrument model.

#### CUDA Pyramid modulation

Run `julia --project=<CUDA environment> benchmarks/cuda/pyramid_fft.jl`.
The [fused mask measurements](../benchmarks/results/cuda-pyramid-fusion.csv)
compare 33 synchronized captured photon-rate replays per layout, rotating
order on an RTX 3080 with driver 620.70.10, CUDA.jl 6.6.0, cuFFT 12.5,
CUDA 13.5 and Julia 1.13.5. One Julia and BLAS thread ran on CPUs 8–15.
Other jobs shared the host. Times exclude camera acquisition, controller
and transport. NaN marks an ineligible fusion trial.

| Float32 side | Points per batch | Packed (µs) | Fused packed (µs) | Graph winner |
| --- | ---: | ---: | ---: | --- |
| 512 | 2 | 358.83 | 322.16 | fused |
| 768 | 16 | 1315.39 | 1204.90 | fused |
| 960 | 24 | 3009.85 | 2719.19 | fused |

The standalone 512² tuner chose native, which took 339.58 µs in the
sensor graph. Complete replay selected fusion at all three eligible
sizes. At 960² a graph search took 1486 ms and a cache hit took 122 ms.
A hit still builds the private callback plan. All ten cases agreed with
CPU photon rates within relative error 4 × 10⁻⁷ for Float32 and 5 × 10⁻¹⁶
for Float64. In a separate fresh-process 960² probe, the first measured fused replay
after reading the result allocated 192 host bytes. Both layouts then
recorded zero bytes across 50 host and 50 device allocation checks each.
CUPTI showed ten separate mask launches averaging 547 µs in ten packed
replays and none in ten fused replays. Fusion won all five subsequent
rounds of 33 paired replays, with median round times of 2.977 ms packed
and 2.695 ms fused.

The [cuFFT store callback](https://docs.nvidia.com/cuda/cufft/index.html#cufft-callback-routines)
multiplies each output of the second forward axis by the transposed
complex mask. The mask-only case uses a separate inverse. Skipping a complex read and
write per sample removes 2 × 960² × 24 × 8 bytes (337.5 MiB) of logical
stack traffic. This excludes mask reads and does not measure physical
DRAM traffic. A 256² synthetic batch took 52.22 µs fused versus 51.20 µs
packed across 101 alternating CUDA event trials. This earlier measurement motivated the original
size cutoff. The tuner now compares those cases on the target device.

For #441, use `taskset -c 8-15 julia --startup-file=no` with the
benchmark project and one Julia, BLAS and FFT worker on the RTX 3080.
The test environment used Julia 1.13.5, CUDA.jl 6.6.0, CUDA 13.5 and
driver 620.70.10. The fused path preserves the precision of the input.
A 1152² ComplexF64 inverse with two planes requested 40.5 MiB of
work area. Its callback shared that storage with the fallback. The
same ComplexF32 transform needed no work area.

[Endpoint trials](../benchmarks/cuda/pyramid_endpoints.jl) capture
the mask with and without load and intensity callbacks. They cover
both field representations, changing weights and poisoned outputs.
At 1152² with four amplitude/phase pupils, going from mask only to
both endpoints changed Float32 from 687 to 601 µs and Float64 from
3949 to 3936 µs. At 960² with four Float64 pupils it went from
3226 to 3244 µs. Endpoint fusion does not always win.

[Complete photon-rate graphs](../benchmarks/results/cuda-pyramid-precision.csv)
from `benchmarks/cuda/pyramid_fft.jl` rotate prepared variants for
33 synchronized rounds. The packed column omits callbacks. The graph
column uses a persisted replay winner. Reported time is the median in
µs, excluding the rest of the instrument. The 16 cases cover sides
64–2048. Maximum relative errors against CPU were below 4 × 10⁻⁷
for Float32 and 9 × 10⁻¹⁶ for Float64. Replay after warmup had zero
measured host and device allocations.

| Side | Type | Tilts | Native | Packed | Graph | Selected callbacks |
| ---: | --- | ---: | ---: | ---: | ---: | --- |
| 256 | Float32 | 8 | 56.96 | 57.66 | 57.31 | None (native) |
| 256 | Float64 | 8 | 430.21 | 373.70 | 348.46 | All |
| 960 | Float64 | 4 | 4374.16 | 3380.86 | 3252.30 | Load and mask |
| 1152 | Float32 | 4 | 897.30 | 790.91 | 633.70 | All |
| 1152 | Float64 | 4 | 5040.58 | 4237.15 | 3997.52 | All |
| 2048 | Float32 | 2 | 1427.31 | 1277.52 | 1009.89 | All |
| 2048 | Float64 | 2 | 7807.74 | 6542.79 | 6163.31 | Load and mask |

Across these 16 cases, graph search took 0.96–6.87 seconds including
compilation effects. Cache hits took 21–489 ms including preparation.
Close choices can change between runs. At 1152² Float64 a separate
search selected load and mask alone. Untuned defaults are unchanged.

For a storage-only check, take the 960² × 24 normalized real planes
from the Float32 sensor replay above. On the host, compare summation
over the tilt axis with Float32 summation after rounding each plane
to Float16. Of 22,118,400 nonzero samples, 3,908,925 rounded to zero.
Relative intensity error was 1.08 × 10⁻⁴. Multiplying by
`32768f0 / maximum(planes)` before rounding and undoing that scale
in Float32 left one zero and an error of 6.41 × 10⁻⁵. Both exceed
the 3 × 10⁻⁵ reference tolerance used here. This one-input calculation
excludes scaling cost and leaves arithmetic precision unchanged.

The first [cuFFTDx experiment](../benchmarks/cuda/pyramid_mathdx.jl)
used MathDx.jl 0.1.1 from DarrylGamrothRegistry in a separate Julia
project with AbstractFFTs, CUDACore 6.6.0 and cuFFT.jl 6.6.0. Each block
runs contiguous forward transforms, multiplies by the asymmetric mask
and runs the matching unnormalized inverse in shared memory. A seeded
cuFFT pair with separate broadcast multiplication provides the reference.
Poison the output before comparison, then alternate 101 synchronized
captured replays per variant after warmup. The reference and fused
outputs agreed exactly on these inputs.

| Axis length | Planes | FFTs per block | Separate cuFFT (µs) | MathDx (µs) |
| ---: | ---: | ---: | ---: | ---: |
| 256 | 8 | 1 | 34.93 | 39.98 |
| 256 | 8 | 4 | 35.04 | 29.06 |
| 1024 | 24 | 1 | 2120.17 | 954.92 |
| 2048 | 2 | 1 | 718.71 | 360.72 |

The original MathDx.jl 0.1.1 descriptor excluded non-power-of-two
lengths and double precision. With MathDx.jl 0.1.2 the same script
also checks 960 and 1152 in both precisions without resampling.
For the complete operator and graph comparison, use a project with
AOS, CUDA, FFTW and MathDx 0.1.2 and run

```sh
julia --project test/cuda/pyramid_mathdx.jl
julia --project benchmarks/cuda/pyramid_fft.jl --mathdx
julia --project benchmarks/cuda/pyramid_fft.jl --mathdx --controls
```

The optional test forces cache hits and changes the mask between
replays. The benchmark includes pupil modulation, axis reordering,
detection and the final reduction. It counts kernel nodes inside the
captured graph, including child graphs. Each replay uses one host
submission regardless of the number of kernel nodes. Compare against
cuFFT with both endpoint callbacks as well as native cuFFT. Graph
search time follows operator tuning and excludes the first compilation
of the block kernels.

For #439 the Float32 cases in `benchmarks/cuda/pyramid_fft.jl`
used instrument-independent synthetic pupils on CPUs 8–15 and an
RTX 3080 with Julia 1.13.5 and CUDA.jl 6.6.0. Each column reports
median synchronized photon-rate replay in µs over 33 rotating rounds.
All graph winners combined load, mask and intensity. The operator
tuner chose mask and intensity at 768² and all three elsewhere.
Maximum relative error against CPU was below 3.17 × 10⁻⁷. Warmed
graph hits allocated zero measured host and device bytes.

| Side | Pupil | Points | Native | Mask only | Operator hit | Graph hit |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 640 | 160 | 8 | 521.33 | 436.29 | 402.19 | 401.41 |
| 768 | 192 | 16 | 1419.43 | 1182.53 | 1134.59 | 1119.00 |
| 960 | 240 | 24 | 3303.00 | 2710.48 | 2457.06 | 2448.64 |

Graph search took 7.03, 1.93 and 2.60 seconds respectively, including
compilation effects. Cached preparation took 0.20, 0.20 and 0.23 seconds.
These times exclude the rest of the instrument. Use
`benchmarks/cuda/pyramid_endpoints.jl` to isolate the callbacks
and repeat the search on the intended device.

The [three-layout results](../benchmarks/results/cuda-pyramid-packed.csv)
cover ten captured photon-rate cases on the RTX 3080, Julia 1.13.5,
CUDA.jl 6.6.0, cuFFT 12.5, driver 620.70.10, one Julia and BLAS thread
on CPUs 8–15. Each row rotates five owners across 33 synchronized replays.
The three forced layouts, operator hit and graph hit all passed CPU
reference checks with zero warmed host and device allocations. The
graph preparation columns include fresh capture and may include compilation,
especially for the first case of each precision.

For Float32 the graph retained native at 64², 128² and 512². At 768²
it chose packed (1.272 versus 1.387 ms native), as it did at 960²
(2.968 versus 3.270 ms). The latter matches the previously qualified
untuned layout. This measures the sensor graph, excluding camera and
controller. A graph cache hit took 21.6 ms to prepare at 960² versus
891 ms for search. Other devices must measure their own choices.

Run `benchmarks/cuda/pyramid_phase_storage.jl` to isolate lazy tilt
evaluation with the same packed plans. The current kernel multiplies two
axis factors per sample. Against precomputed planes at 960² with 240²
pupils and 24 points, factor storage fell from 11,059,200 to 92,160 bytes.
Input formation took 73.73 versus 89.09 µs and the complete synthetic
batch took 2.965 versus 2.980 ms. At 768² with 192² pupils and 16 points
the batch took 1.278 versus 1.285 ms. These are medians of 101 alternating
CUDA event samples after 15 warmups. Intensities matched exactly. Storage
counts exclude shared inputs and FFT scratch. They do not measure DRAM
traffic or establish a compute bottleneck.

The [earlier two-layout measurements](../benchmarks/results/cuda-pyramid-fft.csv)
use Julia 1.13.5, CUDA.jl 6.6.0 and cuFFT 12.5. Each median covers 33
synchronized captured photon-rate replays, rotating forced native,
forced transposed and cached choices. That tuner measured only the FFT
pair with mask multiplication. The full Float64 rate calculation fell
from 62.61 to 44.75 µs at 64² and 90.02 to 75.92 µs at 128² with four
points. Float32 and larger tested grids selected native. The two native
512² Float64 medians differed by 0.13%. Results cover up to 512² and
do not establish capacity or speed on larger grids. Spectrum bytes
exclude provider scratch and temporary measurement arrays.

##### cuFFTDx block expansion

Run `julia --project benchmarks/cuda/pyramid_mathdx.jl --profile` in a
project with MathDx 0.1.2, CUDACore, AbstractFFTs and cuFFT. Each row
times four planes of contiguous FFT, mask and unnormalized inverse, with
one transform per block. This isolates the pair from the packed pupil
gather and return transpose. Set `MATHDX_CUBIN_DIR` to an existing output
directory to save the compiled kernels for inspection.

On an RTX 3080 with CUDA 13.5 and libMathDx 0.5.0, the generated code
selected [Bluestein's algorithm](https://rocm.docs.amd.com/projects/rocFFT/en/docs-5.7.1/design/bluestein.html)
in both directions at 768, 960 and 1152. It evaluates the requested DFT
through a larger convolution without changing the optical grid. We read
the single-byte `is_bluestein_required<…>::value` symbols in the compiled
images using `readelf -Ws` and the section offsets from `readelf -WS`.
Zero-initialized sections count as zero. This is diagnostic evidence for
this build. Runtime selection uses only descriptor traits.

| Side | Block slots | Float32 cuFFT / Dx (µs) | Float64 cuFFT / Dx (µs) | Float64 blocks per SM |
| ---: | ---: | ---: | ---: | ---: |
| 768 | 2048 | 210 / 206 | 983 / 5051 | 3 |
| 960 | 2048 | 319 / 273 | 1766 / 6434 | 3 |
| 1000 | 1000 | 336 / 164 | 2331 / 2138 | 6 |
| 1024 | 1024 | 354 / 181 | 1753 / 1590 | 5 |
| 1152 | 4096 | 445 / 657 | 2499 / 16343 | 1 |
| 2048 | 2048 | 1376 / 661 | 7262 / 6507 | 3 |

Block slots are threads times elements per thread. The driver reports a
residency limit in blocks per SM. Actual occupancy can be lower. Each
latency is the median of 101 alternating synchronized graph replays.
Here cuFFT uses a separate mask kernel. The full sensor also competes
against cuFFT with mask and endpoint callbacks, so an isolated win can
disappear.
For example, at 960² Float32 the isolated pair won but the complete
sensor lost. Use `pyramid_fft.jl --mathdx` for full replay comparisons.
A skipped cuFFTDx trial appears as `NaN` in the corresponding columns.
Run the 768, 1000 and 1024 controls in a separate process with
`--mathdx --controls` to bound the live graph and compilation resources.
The controls use four modulation points in each precision. At 1000²
the pupil spans 250 samples with 50 samples per re-imaged pupil.

For #445 the descriptor check cut the first four-point Float32 operator
search from 5.14 to 0.41 s at 960² and from 5.01 to 0.38 s at 1152².
Both searches kept cuFFT. At 960² with 24 points, graph replay took
2.43 ms before and 2.41 ms after. Treat that small difference as a tie.
Setup includes compilation and depends on prior use in the process.

#### Resizable CUDA sensor transforms

Run `julia --project=<CUDA environment> benchmarks/cuda/sensor_fft.jl`.
The [Bi-O-edge measurements](../benchmarks/results/cuda-sensor-fft.csv)
use the same RTX 3080 setup as Pyramid above. Each median covers 33
synchronized captured photon-rate replays, rotating the default,
prepared native, prepared transposed and cached plans. The tuner selects
forward and inverse independently. Both chose transposed at 64², 128²
and 256² Float64. Cached medians were 108.18, 113.67 and 214.75 µs
compared with 145.08, 180.18 and 236.67 µs by default. At 512² Float64,
both chose native and the cached median was 0.22% slower than default.
All Float32 cases chose native. Every replay configuration passed CPU
parity and warmed host and device allocation checks. These timings apply
to this sensor and exclude preparation and resizing.

#### Whole-graph CUDA FFT tuning

Run `taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" benchmarks/cuda/graph_fft.jl`
in the CUDA environment with FFTW. The [12 measurements](../benchmarks/results/cuda-graph-fft.csv)
used Julia 1.13.5, CUDA.jl 6.6.0, cuFFT 12.5 and an RTX 3080.
Each row compares forced prepared native, per-operator tuning, graph
search and a separate cache-hit build. A and N indicate transposed axes
and native. Bi-O-edge lists forward then inverse. Pyramid reports the
active modulation pair. Each median uses 33 further synchronized replays
in rotating order after search, with zero warmed host and device replay
allocations. Stack graphs include input restoration. FFTW or CPU photon
rates provided the reference.

For 16 planes of 64² ComplexF64, per-operator timing selected native
(32.33 µs). Graph timing selected transposed (30.38 µs, 6.0% faster),
confirmed by a fresh cached build (30.45 µs). The transposed stack adds
1 MiB of spectrum storage. Each AOS capture also reserves 4 MiB of
cuBLAS scratch on this GPU. Other cases agreed on active layouts,
including every Float32 case. Small timing differences for identical
layouts illustrate replay variability.

Setup columns are single warm-process wall times including graph
construction and file I/O. Search took 1.89–33.69 ms including validation
and the final build. Cache hits took 0.19–0.68 ms. Neither figure
includes cold driver or compiler initialization. Recheck on the deployment
workload before choosing [whole-graph tuning](extension-guide.md#choosing-layouts-by-complete-cuda-graph-replay).

#### Interacting FFT layouts in REVOLT graphs

Run the [offline comparison](../benchmarks/cuda/instruments/graph_fft.jl)
with the CUDA instrument environment and the simulations repository root.

```sh
taskset -c 8-15 julia --startup-file=no --threads=1 --project=benchmarks/cuda/instruments \
    benchmarks/cuda/instruments/graph_fft.jl ~/workspaces/codex/adaptive-optics-simulations
```

The [measurements](../benchmarks/results/cuda-instrument-graph-fft.csv)
used Julia 1.13.5, CUDA.jl 6.6.0, cuFFT 12.5, RTX 3080, PipeWireAORTC
0.9.1 and simulations revision `83c846f` with unchanged REVOLT simulation
definitions. The instrument replay fixture uses 240² pupils, five layers,
Fresnel propagation, Fourier detector sampling on Classic and noiseless
detectors. It resolves production YAML into offline test documents.
Each capture includes all five nodes. Reset restores the same phase
screens and mirror command before each search replay. CPU reference
checks cover photon rates and detector frames.

| Model | FFT keys | Trials, sweep → wider | Setup, sweep → wider | Cache hit | Frame, sweep → wider |
| --- | ---: | ---: | ---: | ---: | ---: |
| Copper | 3 | 5 → 8 | 0.43 → 0.82 s | 18 ms | 1065 → 1022 µs |
| Classic | 11 | 13 → 23 | 3.46 → 7.26 s | 26 ms | 1510 → 1511 µs |

The wider search used `extra_trials=10`. Setup includes validation and
a fresh final capture after compiler warmup. Byte counts are cumulative
CUDA allocations during setup, not peak memory. Each frame median uses
60 additional synchronized steps with evolving screens and rotating
order. Warmed steps allocated zero host and device bytes. Maximum
relative photon-rate error was below 5 × 10⁻⁶.

Copper chose identical native layouts in both searches. The frame spread
therefore illustrates variation across independent captures. Classic
changed two matrix choices and showed no measurable advantage. Prepared
keys can include plans unused during replay. Neither result establishes
a speedup from extra trials. Use the [YAML example](extension-guide.md#tuning-a-yaml-instrument-offline)
to evaluate the tradeoff on another workload. The CSV records native (N)
and transposed (A) choices in the sorted key order printed by the script.

### CUDA follow-up to WP32–44

The rtc validation on 2026-12-21 used the environment in
[the cache experiment](#cuda-fft-compilation-cache) and disabled scalar
indexing. Run the following from AOS using a temporary Julia project
developing AOS, AOC and Proper, with CUDA, KernelAbstractions, FFTW,
FixedSizeArrays, FITSIO and YAML installed. Use one Julia and BLAS worker,
set JULIA_KA_CPU_THREADS=1 and pin each command to CPUs 8–15.

```bash
work=$(mktemp -d)
run_check() {
    taskset -c 8-15 julia --startup-file=no --project="$JULIA_PROJECT" "$@"
}
run_check test/runtests_cuda.jl
run_check test/cuda_compiled_paths.jl
run_check test/cuda_proper_optical_train.jl
run_check ../Proper.jl/test/test_cuda_graph_example.jl
run_check ../AdaptiveOpticsCalibration/test/cuda/runtests.jl
run_check benchmarks/cuda/qualification.jl "$work"
run_check benchmarks/weighted_mirror.jl cuda "$work/weighted.csv"
CHECK_ONLY=1 run_check benchmarks/lenslet_batches.jl cuda "$work/lenslets.csv"
CHECK_ONLY=1 run_check benchmarks/entrance_camera.jl cuda "$work/entrance.csv"
```

The AOS CUDA baseline at 552e076e passed 5,606 assertions. The AOS–Proper
optical train passed 1,204, Proper's CUDA example passed 20, and AOC
passed 1,754. The compiled paths passed 7,142 including independent
sample replay. The calibration and compiled-path reruns used the source
of 4191c67e with tuning disabled. All [12 weighted mirror solves](../benchmarks/results/wp32-cuda-recheck.csv)
passed stationarity and independent dense command checks. The WP34
lenslet and WP37 camera checks passed in both precisions. These are software and hardware regressions on simulated
data. CPU-only FFTW wisdom, CPU scheduling and offline reference estimation
have no CUDA implementation. No physical instrument or live loop was run.

[The calibration replay](../benchmarks/cuda/qualification.jl) passed 10,362
checks. CUDA application timings use resident inputs, one synchronization
per sample and 31 trials after warmup. Host and device allocation counters
sample one additional call and may include first-use allocations. They
measure cumulative allocation, including library temporaries, rather than
peak live memory. No allocation-free claim applies to these actions.

#### WP35 on CUDA

The 64-actuator mirror sees 16 signed exposures with duplicate frequencies
and rank six. Both precisions restored all physical buffers after success,
interruption and clipping. Held-out signed predictions matched the independent
batch pseudoinverse. Median preparation and acquisition were 312 and 808 µs
for Float32, 463 and 1,907 µs for Float64. AOC 7d05fe3 used batch SVD on
the device and retained the full command matrix.

[Campaign measurements](../benchmarks/results/wp35-cuda.csv) include three
synchronized samples per phase for three increasing sizes. At 4,096 × 256
Float64 the commands retained 8 MiB and factors 557,056 bytes. Setup allocated
34,670,760 device bytes cumulatively. Median preparation took 36.30 ms and
streaming acquisition took 22.83 ms. See the
[device panel replay](#wp35-device-panel-validation) for the later
memory comparison.

#### WP36 on CUDA

The [correction sweep](../benchmarks/results/wp36-cuda.csv) applies the
same CPU fits to the same synthetic fixtures. The relative matrix difference
from the corresponding CPU model stayed below 1.12 × 10⁻⁷ in Float32
and 2.09 × 10⁻¹⁶ in Float64. Each device action was reconstructed from
basis columns and checked on opposite signs of new commands. The OPD,
command, bias and noise metrics use the reconstructed matrix on the host.
Changed registration and three noise repeats were checked against the CPU
model. Across 176 combinations of precision, seed, severity, model and rank,
the device matrix and CPU matrix made the same eligibility decisions
(OPD error ≤ 0.03, command error ≤ 0.08, relative gain ≤ 1.25).
The dense folded action took about 10 µs versus 36–69 µs for
the factorized and sparse cases. On this small fixture, fold once when
storage permits repeated dense application. This timing does not resolve
model selection for an instrument.

#### WP44 on CUDA

The [inverse sweep](../benchmarks/results/wp44-cuda.csv) applies a CPU fit
with a benchmark-only CUDA implementation of channel scatter, two-sided
products, sparse gather and residual action. It tests the same 24 fits and
dense control per precision on independent inputs and both 48-step feedback
trajectories. Transfers for the simulated host loop are outside the action
timer. Clipping counts matched and all three optical metrics agreed within
the test tolerance. The error column is the maximum difference from the CPU
action divided by the product of the dense inverse Frobenius norm and input
norm. Agreement with a fitted action does not remove its approximation error.
Dense application took 10.73 and 13.75 µs in Float32 and Float64. Compressed
actions took 78–286 µs. Retain the dense reference for this fixture.

#### WP35 device panel validation

Repeat the calibration replay above on Linux with AOS a50517bc plus this
benchmark and [AOC 137c532](https://github.com/DarrylGamroth/AdaptiveOpticsCalibration/commit/137c532e90d32c849be31054bc8a3ad2c5c02f85).
The [campaign CSV](../benchmarks/results/wp35-device-panels.csv) combines
the two spatial files, Float32 first. Zero rows selects batch SVD. Positive
rows select device sampling and host panel QR. For each of three sizes the
reader uses 32 outputs, rank cap 16, relative cutoff 1e-4 and seed 35.
The error compares the recovered response on a new command with the truth
restricted to the retained directions. The small signed mirror case checks
against a separate batch pseudoinverse.

Each stage has three synchronized timing samples and separate memory calls.
Peak bytes measure growth in used memory in the active CUDA pool above its
synchronized baseline after garbage collection. They exclude borrowed
inputs, cached reservations and allocations outside the pool. RSS is the
whole process high-water mark reset for each stage, including Julia, CUDA
and earlier retained pages. Use cumulative allocation columns to distinguish
small changes masked by that baseline. Commands and factors count retained
array payloads beyond the supplied probe geometry and nominal map.

On 2026-12-22 the RTX 3080 replay passed 10,490 checks with Julia 1.13.5,
CUDA.jl 6.6.0 and KernelAbstractions 0.10.9. The simulated mirror retained
rank six and restored its buffers after interruption and clipping with
both batch and 13-row panels. Across 18 campaigns the largest relative
prediction errors were 2.59 × 10⁻⁶ in Float32 and 6.15 × 10⁻¹⁵ in Float64.

| 4,096 × 256 | Rows | Setup peak (MiB) | Setup median (ms) | Acquisition median (ms) |
| --- | ---: | ---: | ---: | ---: |
| Float32 | Batch | 16.53 | 15.05 | 18.02 |
| Float32 | 256 | 0.52 | 25.14 | 19.97 |
| Float64 | Batch | 33.06 | 36.38 | 23.02 |
| Float64 | 256 | 1.03 | 27.01 | 29.11 |

For all panel cases, incremental setup peak equalled one panel plus the
two retained factors. At 256 rows in Float64 the two passes transferred
16 MiB of samples to the host and returned 557,056 bytes of factors.
Cumulative setup allocations on the host rose from 0.22 to 7.79 MB.
The plan no longer held 8 MiB of commands. Acquisition regenerated commands
on the device and used 574,212 additional bytes versus 541,444 for batch.

Choose panels explicitly in AOC when device memory matters. Allow room
for batch fallback at ambiguous singular boundaries. The AOS public
acquisition default stays unchanged. These runs exercise simulated probes
and do not establish physical mirror accuracy or instrument stability.
