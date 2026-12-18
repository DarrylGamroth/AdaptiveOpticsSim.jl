# CPU differential intensity review and mirror-plane feasibility

Local merges on 2026-12-18 brought AdaptiveOpticsSim 468562d3 into main
at 6db24ca9 and public AdaptiveOpticsCalibration b9d6579 into main at
665fca1. The previous heads were 78fca23d and e91eefd. The AOS source,
tests and docs exactly matched the tested branch. The AOC merge tree
matched its tested branch in full. Pending satellite-spot and dependency
edits in public AOC main were excluded and verified unchanged.

The simulations branch at 1870468 remains separate. It includes two
calibration updates after the fork at 63de4419. The working simulations
checkout at 903a5b3 has its own staged and unstaged changes. Review that
divergence and require registered package versions before integrating
the instrument selector. No deployed bundle or dependency changed here.

## Package review

AOS prepares a private fixed monochromatic pupil, train and coherent
reference on CPU. The differential call accepts a finite increment in
metres. With h = π ΔOPD / λ, the change at the screen is
i B = i E₀ 2 sin(h) exp(ih). After linear propagation, the exact
signed intensity change is |B|² − 2 Im(conj(E₀) B), where E₀ and B now
denote the propagated fields. This avoids subtracting two rounded bright
intensities. Ordinary integrated intensity still requires nonnegative
flux. Only the linear overlap sum is shared. Reference geometry stays
Float64 even with ComplexF32 fields. Retain one owner per fixed reference
and simultaneous worker. Changing the input wavefront requires a new
reference, so the fixed pupil calculation cannot replace the changing
atmosphere in the history study.

AOC's InteractionMatrices.DifferentialMeasurement fits its prepare/process
interface. It combines signed, registered, same-unit CPU images after
propagation in row-major order. Its plan retains the shape and tuple of
weights. Scratch and product are separate vectors. Aliasing, dimensions
and finite output are checked before publication. Apply CentralDifference
to the positive and negative responses separately from this image combination.

The two extra ComplexF32 grids cost 144 MiB per CAL2 phase at 3072²,
288 MiB for two owners, excluding train storage, snapshots and FFT
workspaces. Each 1024² grid would add 8 MiB. The supplied handoff observed
zero warmed heap allocations with preallocated buffers. This run repeated
the numerical checks and did not time the algorithms or remeasure allocation.

## Reproduction of the CAL2 check

The [held-out cases](cal2.csv) reproduced a worst SCC command error of
0.71869% for absolute ComplexF32 subtraction, **0.09863%** with the
differential path and 0.09866% for the ComplexF64 reference. The
[push–pull response](response.csv) differed by 0.00746% in Frobenius
norm. The respective condition numbers were 9.70019 and 9.70013 on
the three probed columns. This does not establish full-matrix conditioning.

The CAL2 selector passed 32/32 checks. The AOC CPU package suite including
Aqua passed, along with AOS API (440), pixel (85) and signed intensity
(92) checks. The first sandboxed POCL invocation failed to link a CPU
kernel. The same checks passed with the host cache available.

## SPIDERS experiments

[Internal DM](internal.jl) applies the perturbation after mapping the
128² screen onto the correct plane, downstream of the entrance relay.
Use the actual SCC graphs and pupil and mask FITS data at simulations
903a5b3. Use zero entrance OPD and zero additional reference DM OPD.
The input probe is a signed sinusoidal OPD product with periods 34 and
38 samples. Retain Float64 geometry. Compare ordinary and differential
ComplexF32 images with the difference of two ComplexF64 absolute images.

| Fringed train | Worst ordinary relative error at ±0.10 nm | Worst differential error |
| --- | ---: | ---: |
| Nominal, 1024² | 0.01987% | 0.000221% |
| PROPER, integrated 221² | 0.01440% | 0.000221% |

The [zero and finite tests](internal.csv) also checked a zero response
in code and a 10 nm amplitude. The prototype recomputes the prefix for
each field and reuses the actual surface and interpolation operators.

[Compiled paths](paths.csv) have three distinct mirror prefixes, one per
wavelength anchor. All normalize before the DM and have no additional
normalization or live screen downstream. The fitted model has 15 path
and anchor pairs and 13 fast paths with ghosts, versus three pairs and
one fast path without ghosts. Both use eight spectral channels.

[The compiled prototype](compiled.jl) operates at the standalone model's
128² DM input, before detector MTF. It tests a +0.10 nm probe on both
chop arms and both fitted models. Propagate the signed field through
closed and pinhole branches. A fixed free ghost belongs in the reference
only. Combine path amplitudes, spectral interpolation and mode factors
before evaluating the cross term in each coherent mode. Sum intensity
changes over modes and channels. The dense contraction is an offline
check restricted to these bounded data. Production range-safe arithmetic
and optimized schedules are unchanged.

Across four [compiled comparisons](compiled.csv) the worst error fell
from 0.19886% to 0.000539% using Float32 synthesis. Widening the final
sum gave 0.000538%. These are image errors at one command, distinct
from the held-out CAL2 command errors above.

A production extension should cache the incident field and reference
at each distinct screen location for a fixed illumination, with explicit
invalidation for moving pupils. Three 512² ComplexF32 incident grids
would cost 6 MiB before retained output fields. Validate nonzero baselines,
multiple commands, reference updates, spectral range, pixel MTF, the
prepared and merged traversal schedules, and peak storage first.
No new public support for internal screens or compiled paths is implied.

## Run

Julia 1.13.5, Proper 0.4.7 and one Julia and BLAS thread. Follow
“Differential intensity integration” in the simulations MIGRATION.md
at 1870468 for the temporary Julia project with both local packages.
Use the simulations root at 903a5b3 for SPIDERS. All tests here are CPU-only.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
julia --startup-file=no --project="$ENVIRONMENT" -e 'using Pkg; Pkg.test("AdaptiveOpticsCalibration")'
julia --startup-file=no --project="$ENVIRONMENT" -e 'using AdaptiveOpticsSim, Test; include("test/reviewed_supported_api.jl"); include("test/testsets/pixel_integration.jl"); include("test/proper/differential.jl")'
julia --startup-file=no --project="$ENVIRONMENT" "$VALIDATION/test/cal2_precision.jl"
here=benchmarks/results/platform/2026-12-18-differential-optics
for task in internal paths compiled
do
    julia --startup-file=no --project="$ENVIRONMENT" "$here/$task.jl" "$SIM/spiders" "$OUTPUT/$task.csv"
done
```
