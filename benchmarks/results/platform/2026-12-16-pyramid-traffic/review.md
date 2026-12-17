# CPU, CUDA and AMDGPU implementation review

The scan covered the 225 Julia files and one HIP source file under `src/`
and `ext/` after the [Pyramid changes](README.md). It compared windows of
six substantive lines after normalizing whitespace and common vendor type
names. It also inventoried execution-style methods and kernels, then traced
selected call paths manually. This is a targeted review of shared patterns.
The scan can miss equivalent functions written differently and can flag
intentional contracts. CUDA evidence is source-only.

The 178 KernelAbstractions kernel definitions already give the accelerators
a common numerical implementation in many places. The best example is
[pupil formation](../../../../src/optics/electric_field.jl#L1). The CPU
loops over the illuminated rectangle, the kernel fills the padded destination
in one launch and both use the same scalar arithmetic. Apply this pattern
when memory traversal differs and the equation is identical.

## Priorities

1. **Proper train traversal, high confidence in the allocation site.**
   The [CPU traversal](../../../../ext/AdaptiveOpticsSimProperExt.jl#L529)
   zips steps and masks with `foreach`. All 59 samples in one profiled
   GPI2 step passed through that line. The [prepared segment executor](../../../../ext/proper_prepared_train.jl#L196)
   addresses a surface by typed index. Check inference and measure the cost
   of iteration separately from each operation before choosing a solution.
   A per-index function barrier could help, but the profile alone does
   not prove boxing. Preserve checkpoint, geometry and mask order, and
   measure compilation as well as warmed allocations. Avoid indiscriminate
   unrolling of long trains.
2. **Atmosphere interpolation, high confidence in duplication.**
   [CPU extraction](../../../../src/atmosphere/multilayer.jl#L359) and
   [accumulation](../../../../src/atmosphere/multilayer.jl#L422) repeat
   the same nested loop apart from assignment versus addition. Both GPUs
   use [one sampler](../../../../src/atmosphere/multilayer.jl#L12).
   Share the four-corner weighted sum and one CPU loop with a specialized
   write operation. Retain the CPU row invariant, column-major access
   and current wrapping logic. The device path normalizes the origin first.
   Verify negative offsets, multiple wraps, fractional footprints and
   Float32 near the periodic boundary before changing coordinate arithmetic.
3. **Four-pupil sensors, high confidence in the common equations.**
   [Bi-O-edge](../../../../src/wfs/bi_o_edge/setup.jl#L318) generates the
   same centering angle as Pyramid in both a CPU loop and a GPU kernel.
   Its Float32 path forms the full angle in radians. Try the compact
   Fraunhofer table against a high-precision reference first. Numerical
   improvement is plausible but unmeasured. The [Bi-O-edge](../../../../src/wfs/bi_o_edge/optics.jl#L147)
   and [Pyramid](../../../../src/wfs/pyramid/optics.jl#L340) sodium
   kernel caches also repeat scale, tag and invalidation logic. Share that
   preparation while leaving the four branch convolutions and single
   Pyramid image distinct. Verify LGS profiles and gain-camera outputs.
4. **Detector preparation, high confidence in repeated contracts.**
   [CCD](../../../../src/algorithm_graphs/nodes/detectors.jl#L177),
   [CMOS](../../../../src/algorithm_graphs/nodes/detectors.jl#L554) and
   [EMCCD](../../../../src/algorithm_graphs/nodes/detectors.jl#L896)
   declare the same photon-rate and binned-frame ports and repeat the
   angular metadata conversion. The execution owner is already shared.
   Extract port and input constructors. Keep sensor-specific default
   gains, limits and noise policies explicit. The [file readers](../../../../src/algorithm_graphs/configuration/graph_files.jl#L1388)
   repeat common conversions too. Preserve schema errors and defaults.
5. **GPU capability checks, lower priority.**
   [AMDGPU](../../../../ext/AdaptiveOpticsSimAMDGPUExt.jl#L60) and
   [CUDA](../../../../ext/AdaptiveOpticsSimCUDAExt.jl#L286) repeat
   identifier conversion and runtime availability checks. Keep the
   one-based HIP versus zero-based CUDA distinction explicit. A common
   preflight could also check host-copy shapes. Keep pointer acquisition,
   stream tracking, event waits, capture and FFT handle lifetime in their
   respective extensions. Test both runtimes before changing these paths.

## Boundaries worth preserving

- Both GPU backends already call the shared [Pyramid modulation and reduction kernels](../../../../src/wfs/pyramid/setup.jl#L15).
  Backend-specific batch limits, axis layouts and callbacks reflect
  different library and memory costs. The 1024² transpose result is a
  concrete reason to benchmark each layout on each target.
- [Detector noise](../../../../src/detectors/frame_capture.jl#L74) has
  repeated matrix and cube methods. On [AMDGPU](../../../../ext/AdaptiveOpticsSimAMDGPUExt.jl#L512)
  the host mirror strategy also has prepared counter-RNG overrides that
  enqueue device sampling. Merging these solely by method shape risks
  introducing a host copy or changing the draw sequence. Trace ordinary
  and prepared RNG paths separately before consolidating rank dispatch.
- Public synchronous calls, enqueue-only execution and captured replay
  differ in completion obligations. Share numerical bodies and retain
  the caller's completion policy. No new device trait is needed for
  numerical helpers already expressible by dispatch.

## Resolution of the five findings

This follow-up used the same main checkout, baseline and fitted applications as
the [Pyramid measurements](README.md). The starting tree also contained that
uncommitted Pyramid work and its benchmark and test updates. The original
findings above describe the code at review time.

1. **Proper traversal.** In the same process, a 29-step prescription alternating
   gain, circular mask, free propagation and lens allocated 31,232 bytes with
   paired `foreach` and 29,920 with indexing. At 100 steps the values were
   354,656 and 335,200. Reusing the runtime-OPD executor with literal tuple
   indices produced the same complex field and zero bytes at both lengths.
   Homogeneous trains use a loop. Ordinary trains have no admission length
   limit, so above the existing 256-step generation budget they also use the
   loop and may still box heterogeneous entries. Each surface retains its
   checkpoint. No optical operation was moved.
2. **Periodic sampling.** Extraction and accumulation share one scalar formula,
   a contiguous CPU loop and a single device kernel. The write operation
   selects replacement or addition. The CPU uses the original unwrapped
   coordinates and the accelerator keeps its original normalization. Tests
   cover negative and multi-period motion, fractional footprints and the
   Float32 predecessor of the wrap point. Direct warmed CPU calls to both
   operations allocated zero bytes. Splatting an argument tuple inside the
   allocation probe itself added 64 bytes.
3. **Four-pupil sensors.** Bi-O-edge uses the same compact phases as Pyramid
   on initial preparation and resize. At side length 1024, comparison of
   all 2047 coefficients against 256-bit `cispi(−(n+1)s/n)` reduced maximum
   absolute error from 4.34 × 10⁻⁴ to 3.77 × 10⁻⁸ for Float32 and from
   9.45 × 10⁻¹³ to 8.07 × 10⁻¹⁷ for Float64. At 31 samples the new maxima
   were 3.10 × 10⁻⁸ and 3.37 × 10⁻¹⁶. The shared sodium cache keeps the
   original scratch buffer per sensor and rechecks the profile tag.
4. **Detectors.** Inspection corrected the initial finding. Only CCD and CMOS
   convert arcseconds to radians. EMCCD keeps normalized pupil coordinates.
   The three share port construction and metadata assembly. InGaAs and
   avalanche HgCdTe share validated configuration options. Avalanche fields
   remain exclusive to HgCdTe.
5. **Device selection.** The shared preflight takes the vendor constructor,
   runtime check and first valid identifier. CPU tests exercise both origins,
   conversion overflow, non-integer IDs, failed runtime and failed lookup.
   Prepared transfers share the shape check. Pointers, empty-copy handling,
   stream ownership and waits stay in the extensions. CUDA was idle, so its
   wiring has source review and mock coverage only.

### CPU graph measurements

Run [cpu.jl](cpu.jl) as in the previous experiment with a fresh output
directory. Use `before` on the compact Pyramid baseline and `after` with
the traversal change. These measurements preceded the other refactors.
The compilation times are Julia's reported compile time during configuration
and the complete trial respectively. They include first execution and
verification. Each pair used fresh processes and ran GPI2 before Copper.

| Graph | [Before](train-before.csv) | [After](train-after.csv) | Bytes/step | Configuration compilation | Trial compilation |
| --- | ---: | ---: | ---: | ---: | ---: |
| GPI2 | 369.23 ms | 317.57 ms | 24,624 → 0 | 40.52 → 33.50 s | 10.68 → 9.23 s |
| Copper | 462.76 ms | 395.33 ms | 0 → 0 | 3.98 → 3.52 s | 0.91 → 0.81 s |

The unrelated Copper control improved by a similar fraction, so these
single-process pairs do not establish a timing gain. All 12 warmed steps
in each updated graph allocated zero bytes. The four GPI2 comparisons had
maximum relative errors of 2.78 × 10⁻⁷ in the field, 1.07 × 10⁻⁷ in the
native image and 6.46 × 10⁻⁹ in flux. Copper matched exactly. Both resets
reproduced their first frames.

### Validation

Julia 1.13.5 ran with one Julia and one BLAS thread. The CPU selectors
used the root project with the [application environment](README.md#reproduction-and-checks)
on the load path for YAML. The Proper and AMDGPU checks used that environment
directly. Commands ran with `--startup-file=no --compiled-modules=existing`.

| Coverage | Passing assertions |
| --- | ---: |
| `test/runtests.jl core-optics ka-cpu wfs-common wfs-pyramid-bi-o-edge atmosphere` | 3,724 |
| `test/runtests.jl algorithm-graphs graph-input-copy` | 2,565 |
| Rechecked declarative detector selection and InGaAs YAML after adding coordinate and schema assertions | 126 |
| `ingaas-detector-node` and `hgcdte-avalanche-detector-node` files | 188 |
| `test/test_proper_optical_train.jl`, runtime OPD, prepared train and shared prefix on CPU | 1,048 |
| AMDGPU device selection, atmosphere, sodium, Pyramid, WFS and detector checks | 327 |
| `test/amdgpu_proper_capture.jl` including prepared train checks | 963 |
| AMDGPU HIL command adoption, failed transfers, reset and prepared buffer shapes | 127 |

The detector recheck overlaps the graph suite. Proper tests covered both
ordinary and runtime OPD branch suffixes, interruption, mask reuse, numerical
parity and reset. The [OPD traversal benchmark](../2026-12-16-application-startup/opd_loop.jl)
also reproduced identical complex fields with three alternative loops.
Only the generated mixed traversal allocated zero bytes in that benchmark.

The focused AMDGPU selection ran with scalar indexing disabled. It included
tilted Bi-O-edge images and flux against CPU, fractional Pyramid shifts, gain
camera, callback lifetime, captured replay and reset. Reproduce it from the
repository root with the following Julia calls.

```julia
import AMDGPU
include("test/runtests_gpu_target_common.jl")
AMDGPU.allowscalar(false)
tag = Backends.AMDGPUBackendTag
storage = AMDGPU.ROCArray
run_optional_exact_compute_device_checks(tag, storage)
style = Backends.execution_style(AMDGPU.zeros(Float32, 1))
atmosphere_axis_checks(backend_selector(tag), storage, style; T=Float32)
run_captured_atmosphere_replay_smoke(tag)
run_optional_sodium_layer_profile_wfs(tag, storage)
check_sodium_layer_profile_wfs(backend_selector(tag), Float32)
run_optional_pyramid_fractional_shift_checks(tag, storage)
run_pyramid_fft_checks(storage)
include("test/amdgpu/pyramid_fft.jl")
run_captured_wfs_replay_smoke(tag)
run_captured_detector_replay_smoke(tag)
include("test/gpu_hil_command_adoption.jl")
run_gpu_hil_command_adoption(storage, AMDGPU.stream, AMDGPU.HIP.isdone)
```

The [Radeon graph measurements](README.md#full-graph-intensity-store)
include the final scientific changes and the allocation counters for the
intensity-store experiment.
