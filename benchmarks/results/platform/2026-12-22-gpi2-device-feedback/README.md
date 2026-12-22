# CUDA feedback in a closed-loop optical simulation

[AOS #451](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/451)
compares two ways to run the same calibrated GPI2 controller in a single
Julia process. Both use the production CUDA optical plant, a 960² Pyramid
FFT grid and a 0.5 ms model period. The controller reads the current
detector frame and sets commands for the next exposure. Its sign, gains,
limits, delayed constraint feedback and modelled tip-tilt response stay
fixed. This measures unpaced simulation throughput.

**The complete optical loop ran 1.77× faster** with the controller on
the RTX 3080. Median elapsed time fell 43.6%. Across four seeds, the
largest change in a trailing mean residual was 0.0245 nm. The speedup
includes the entire change in controller execution and handoff. It
cannot be attributed to GEMV alone.

| Control | Step median (ms) | Step p95 (ms) | Slowest step (ms) | Mean residual RMS (nm) |
| --- | ---: | ---: | ---: | ---: |
| CPU, one BLAS thread | 4.868 | 5.022 | 5.787 | 53.115 |
| CUDA | 2.746 | 2.764 | 2.842 | 53.109 |

Each timing column uses the median of four per-seed statistics except
the slowest step, which is the maximum over all timed steps. The
residual column averages the four trailing means. Both loops saw
identical first frames and incident OPD histories for each seed.
All four static probes passed with a maximum difference of 0.000545 nm.
The largest command difference for identical camera inputs was
0.00387 nm, including recovery after dark frames. These results support
faster simulation at comparable accuracy for this prescription and run
length. They establish neither increased optical fidelity nor long-term
stability.

## What runs where

The host baseline uses the existing in-process camera and command
buffers from the [grid study](../2026-12-22-gpi2-loop/README.md). The
[shared simulator tool](https://github.com/DarrylGamroth/adaptive-optics-simulations/pull/78)
instead binds plant outputs and inputs to a captured FilterGraphs controller.
The dense reconstruction adapter uses cuBLAS GEMV. Both mirror projections
and both feedback projections also selected cuBLAS. The plant and
controller remain separate graphs. Each step still includes device copies,
status checks, command finiteness checks and synchronization. The device
path avoids a host round trip of 116,160 bytes of UInt16 camera data
and 9,612 bytes of Float32 commands per exposure. The command count
includes 97 woofer, 2,304 tweeter and two tip-tilt values.

## Accuracy checks

The [acquisition](../2026-12-22-gpi2-loop/acquire.jl) measured the full
1,509-mode response with ±20 nm probes. The fit retained 1,444 modes.
The harness verifies the baseline prescription identity and SHA-256
digests of the graph and calibration artifacts before varying only the
atmosphere seed. The calibrated graph digest was
`d288e7cf265d61c746815d8cd86b36fe4a3dde623bb19a7fd773534f09bb1030`.

- [Static probes](static.csv) use the noise-disabled calibration plant.
  Each begins from zero commands. After 48 exposures the mean over the
  last eight must be below 80% of the initial piston-removed pupil RMS.
  The two means must agree within 0.05 nm.
- Each seed also supplies 128 identical camera inputs to both controllers.
  Only the CUDA commands drive the optics in this pass. A zero image
  inserted after sample 64 must return insufficient flux on both paths.
  The device consumer must remain uncalled, commands must hold and
  processing must resume. The maximum absolute command difference over
  all channels and valid samples must remain below 0.05 nm OPD.
- [Production trajectories](paired.csv) close each loop independently
  for 512 noisy frames. A paired digest covers the first raw exposure
  and every atmospheric OPD map. All nominal commands must be finite
  and inside the prescribed limits. For frames 257–512 each mean residual
  must improve on the incident RMS and the paired means must agree
  within 1 nm. Later detector frames may differ as rounding propagates
  through the loop. The comparison tolerances are regression checks for
  this experiment. They do not establish an instrument error budget.

## Timing

Use a separate replay after reset and 64 warm-up steps. Each of 512
measurements includes the optical step, controller, feedback, command
adoption and CUDA synchronization. Alternate host-first and device-first
by seed. Exclude compilation, preparation, tuning, diagnostic readback,
hashing and the accuracy checks. No hardware, services or live data
transport participate.

## Scaling

The Float32 reconstructor alone has 1,509 × 11,104 coefficients, or
63.92 MiB. Each dense evaluation still has to use those coefficients.
The storage cost is 4 × measurements × outputs bytes. For example,
8,642 controlled sites and an illustrative 20,000 measurements would
require 691 MB for one matrix. The site count comes from the
[STARLITE mirror study](https://github.com/DarrylGamroth/adaptive-optics-simulations/blob/a444b7e1eef76324d917004544044143fd43e360/benchmarks/starlite-elt-scao/README.md).
That study uses an ideal surface fit and supplies no measured timing for
this controller. The binding accepts supported captured algorithms without
asking for a dense matrix. A matrix-free alternative would need its own
accuracy and scaling comparison.

## Reproduction

AOS c81b4436, adaptive-optics-simulations a444b7e (based on e849bfd),
AdaptiveOpticsCalibration 8ab9395 and Proper.jl 68169ce in sibling
directories. The existing rtc-main checkouts started clean. Julia 1.13.5,
CUDA.jl 6.6.0, MathDx 0.1.2, FilterGraphs 0.12.1, FilterGraphAlgorithms
0.14.1, FilterGraphPipeWire 0.6.1, PipeWireAORTC 0.10.0 and
AdaptiveOpticsSimPipeWireHIL 0.6.2. Ryzen 9 9950X3D on CPUs 8–15
and RTX 3080 with driver 620.70.10. Use the project registries,
at least 2 GiB free plus Julia caches, and run from the AOS root.

```bash
export JULIA_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
mkdir -p "$work/run/env"
sim=$(realpath ../adaptive-optics-simulations)
dir=benchmarks/results/platform/2026-12-22-gpi2-device-feedback
cp "$sim/gpi2/Project.toml" "$work/run/env/"
j=(taskset -c 8-15 julia --startup-file=no --project="$work/run/env")
"${j[@]}" -e '
    using Pkg
    Pkg.develop([PackageSpec(path=abspath(p)) for p in
        (".", "../Proper.jl", "../AdaptiveOpticsCalibration")])
    Pkg.add([PackageSpec(name="CUDA", version=v"6.6.0"),
        PackageSpec(name="MathDx", version=v"0.1.2"), PackageSpec(name="KernelAbstractions")])
'
export PIPEWIREAO_PREFIX=$("${j[@]}" -e 'using PipeWireAO_jll; print(PipeWireAO_jll.artifact_dir)')
(cd "$sim" && "${j[@]}" tools/build.jl gpi2 "$work/app" gpi2/profiles/simulator/profile.yaml \
    --host gpi2/profiles/simulator/host.cuda.example.yaml)
args=("$sim" "$work/app" "$work/results" cuda 960)
"${j[@]}" "$dir/../2026-12-22-gpi2-loop/acquire.jl" "${args[@]}"
"${j[@]}" "$dir/run.jl" "${args[@]}"
```

The shared harness redirects the parser prefix in a temporary tools copy.
Only the default optical grid is used. Keep the generated bundle local
to this experiment. The run writes both CSV files under `$work/results`.
