# Pupil OPD and four-pupil modulation

The GPI2 production graph at adaptive-optics-simulations `63de441` runs a
240 × 240 Float32 pupil through three consecutive mirror additions, a
Proper relay, Pyramid optics, EMCCD and frame conversion. Both arms use the
generated YAML and the same inputs. The [driver](gpi2.jl) adds the two
intermediate OPDs as graph outputs for the materialized control. This keeps
the original two-input additions and buffers without copying them to the host
during timing. The lazy arm uses the unmodified document. This is a paired
comparison of execution strategies in one process, with both graphs resident.

Each sample evaluates ((atmosphere + woofer) + tweeter) + tiptilt in that
order. Deferring the two private partial sums removes two addition passes and
450 KiB of intermediate storage. Avoiding one write and one read per partial
sum saves 900 KiB of logical array traffic per step. These are array sizes,
not measurements of DRAM transactions. Exposing, delaying or sharing a partial
sum preserves the materialized value. Grouped streams keep all boundaries.

## Measurements

Time covers warmed synchronous `step_graph!` including command response,
optics, acquisition and completion. It excludes setup, capture and reference
readback. Six pairs alternate which graph runs first. Each arm runs two steps
per CPU pair or eight steps per GPU pair. Times are medians of all frames.
The paired change is the median of six within-pair changes of medians.
Unrelated host activity was present. Small timing differences should be
treated as inconclusive.

| Trial | Device | Materialized ms | Lazy ms | Paired change |
| --- | --- | ---: | ---: | ---: |
| OPD | [CPU](opd-cpu.csv) | 249.475 | 235.347 | −1.24% |
| OPD | [CUDA](opd-cu.csv) | 3.433 | 3.421 | −0.21% |
| OPD | [AMDGPU](opd-amd.csv) | 32.270 | 31.959 | −0.36% |
| Repeat | [CPU](repeat-cpu.csv) | 241.343 | 238.943 | −1.05% |
| Repeat | [CUDA](repeat-cu.csv) | 3.348 | 3.354 | +0.35% |
| Repeat | [AMDGPU](repeat-amd.csv) | 30.102 | 30.245 | −0.15% |

The CPU paired median improved by about 1% in both trials. CUDA changed
sign on the repeat and Radeon varied substantially between pairs. The
measurements support a reduction in intermediate storage. They do not
establish a GPU frame-time improvement.

The first trial used the existing Pyramid modulation code. The repeat used
the shared implementation and built the lazy graph first. Both trials
compare the two OPD strategies within each pair. GPI2 uses Pyramid, so these
timings cannot establish Bi-O-edge speed. Across the two CPU processes the
maximum difference in photon rate was 7.32 × 10⁻⁸ relative L2 and 3.04 × 10⁻⁹
relative flux. All other CPU probes were byte-identical.

## Numerical checks

After reset, three command vectors exercise zero and nonzero mirror commands.
The driver recomputes the left-associated pupil sum from the four independent
planes. It requires exact agreement across both arms and their reset repeats
for all eight products, including noisy frames, and checks the final frame
after timing. Both GPUs capture all eleven declared nodes. CPU uses the
ordinary stream graph. The declared node count includes deferred additions.

All 72 timed blocks recorded zero Julia heap bytes. GPU allocation counts
were unchanged. Across both trials and three probes the maximum GPU versus
CPU relative L2 error was 2.41 × 10⁻⁷ in pupil OPD and 2.52 × 10⁻⁶ in photon
rate. The maximum relative flux error was 7.29 × 10⁻⁸. The three separate
mirror outputs agreed exactly.

The EMCCD has gain 5000, clock-induced charge and read noise enabled. CPU
uses a sequential SplitMix64 RNG and GPU graphs use counter-based sampling.
The same seed does not identify the same individual noise draws across
these paths. The [probe errors](parity.csv) include both stochastic products
for context. Only the optical products have a cross-backend tolerance gate.
The final column uses the absolute difference of sums divided by the CPU
sum of absolute values, which gives relative flux for nonnegative images.

## Modulation checks

Both sensors now construct the incident field from two complex axis factors
per tilt, with √w applied once to field amplitude. For N pupil samples per
axis and P tilts this reduces Bi-O-edge storage from N²P to 2NP complex
values. OPD inputs reuse exp(2πi OPD/λ) across the tilts. A supplied complex
field already carries this phase. Bi-O-edge writes into the padded transform
input directly. Each of its four inverse transforms contributes intensity
to its own tile. Laser-guide-star blur is applied per branch when present.

The dense host reference in `test/bi_o_edge_modulation.jl` uses three unequal
weights including zero, both centering modes, and both OPD and electric-field
inputs. It checks images and flux at relative tolerances of 3 × 10⁻⁵ for
Float32 and 2 × 10⁻¹² for Float64. The centered, blur-free prepared Bi-O-edge
stage is captured directly on both GPUs. Other modes use the synchronous
path. Bi-O-edge has no separate native graph adapter or persistent optical
state. Replay checks change and restore the input and poison the output.
Graph reset is tested through the OPD and Pyramid graphs.

## Reproduction

Local main at `2302d72e` in AdaptiveOpticsSim.jl plus the accompanying
changes. The existing REVIEW.md edits and 2026-12-14-fft-pairs directory
are unrelated. Julia 1.13.5, FFTW.jl 1.10.0, PipeWireAORTC 0.9.1,
AdaptiveOpticsSimPipeWireHIL 0.6.1, Proper 0.4.7, Ryzen 7 6800H, GeForce
RTX 3080 with CUDA.jl 6.6.0, Radeon 680M with AMDGPU.jl 2.13.1 and ROCm
7.2.1. The project requires Julia 1.13. The generated simulation YAML SHA256
is `b8f4745aa3e6b4600fbcdf6505d71aeacd2ac8fd111a8a25d38e2a24a64878ff`.

Run from the AOS checkout with application environments resolving this
checkout, the packages imported by the driver and the respective GPU package.
Use an empty temporary directory for RESULT. CPU writes binary references
there before either GPU runs. Set LAZY_FIRST=1 for the reverse build order.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HSA_OVERRIDE_GFX_VERSION=10.3.0
unset GPU_MAX_HW_QUEUES
driver=benchmarks/results/platform/2026-12-17-opd-modulation/gpi2.jl
for device in cpu cu amd
do
    project=$APP
    if [ "$device" = amd ]
    then
        project=$AMD
    fi
    julia --startup-file=no --compiled-modules=existing --project="$project" \
        "$driver" "$device" "$SIMULATIONS" "$RESULT"
done
```

## Focused regression checks

Run the CPU selectors `algorithm-graphs`, `wfs-common` and
`wfs-pyramid-bi-o-edge` with `test/runtests.jl`. The focused GPU checks
use the [Pyramid replay commands](../2026-12-17-pyramid-demand/README.md)
with these additional calls inside the GPU test set.

```julia
storage = Backends.gpu_backend_array_type(B)
check_opd_composition(storage)
check_edge_modulation(backend_selector(B), grouped_allocation_stats(B))
run_optional_sodium_layer_profile_wfs(B, storage)
```

The CPU graph and sensor suites passed 2,635 and 1,665 checks respectively.
The focused OPD test passed 32 checks after adding grouped execution and
schema rejection. Those 32 include 26 already counted in the graph suite.
CUDA passed 1,137 focused checks and 956 modulation storage checks.
AMDGPU passed 382 focused checks.
