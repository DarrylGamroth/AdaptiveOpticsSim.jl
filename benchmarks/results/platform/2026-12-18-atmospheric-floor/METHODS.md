# Measuring a false static signal in CAL2

[Analysis plan](ANALYSIS_PLAN.md) · [Results](README.md) · [Previous probe experiment](../2026-12-18-alternating-probes/README.md)

## Optical inputs

Reset the GPI2 production graph and its [controller](../2026-12-17-modal-calibration/upstream.jl)
for each atmosphere seed 89–92. Set detector seeds to 1089–1092 respectively.
The loop retains the UInt16 detector, previous-frame normalization, actuator
limits, clipping feedback and next-step command application. Discard the first
128 samples. Keep 640 corrected pupil OPDs per sky at 2 kHz. Check that the
first piston-removed pupil differs between every pair of seeds. The four
simulations use the same atmospheric model. Time samples and the two
successive 160 ms rotations within one sky are correlated.

Use the same corrected pupil for all three CAL2 arms. Render the intensity
with zero additional command and with each sign of a 2.5 nm RMS mirror probe.
Change direction every 40 ms, following modes 1, 2, 29 and 30. The response
comes from the physical GPI2 tweeter command maps. The probe acts downstream
of the fast loop with instantaneous settling. It consumes no shared stroke
in the model. There is **no injected science aberration**. Every estimated
coefficient is an error. Keep upstream sensing noise but omit CAL2 detector
noise, so this is a conditional optical floor for a particular estimator.
It includes fast-loop residuals and flat calibration mismatch.

## Timing

[Schedules](timing.jl) use the same 0.5 ms clock for all states. Average
intensities over each exposure. Let e be its duration, h the start delay
from fringed to unfringed and d the start delay between probe signs.
In the forward SCC probe order the four starts are 0, h, d and d+h.
Ordinary SCC uses only 0 and h. LLOWFS has no chop. Reverse the sign
order, chop order and both, retaining the correct optical sign for each
read. An SCC chop period is 2h at uniform cadence.

* Test e of 0.5, 1, 2, 2.5, 5 and 10 ms. Positive h uses the same grid
  with h ≥ e. Test positive d of 0.5, 1, 2, 2.5, 4, 5, 10, 15, 20 and
  30 ms where d ≥ h + e and d + h + e ≤ 40 ms.
* In `single`, center one group per direction in the slot, rounding
  the start down to a clock tick. This holds the read count fixed.
  An applicable lag of zero is a simultaneous simulation control.
  The `control` column distinguishes this from an unused lag.
* In `continuous`, fill the slot with whole cycles, keeping a uniform
  spacing between reads. For SCC probing d = 2h. For LLOWFS probing the
  spacing is d. Center each read in its interval. Spacing greater than
  e introduces dead time. Back-to-back reads use all available time.
  At one group per slot the two designs can coincide. The 328 rows
  are settings, not independent experiments. The LLOWFS probe stays
  on one direction for a full slot even at short pair intervals.

## Calibration and score

Use the flat intensities F and the four derivatives J in intensity per
nm at each probe setting. Measure J by ±0.5 nm push–pull. Subtract the
flat before combining arms. For ordinary LLOWFS use I − F and J directly.
For SCC apply the fringed minus unfringed difference to both terms first.
With p = 2.5 nm, stack the following rows across probe directions j.

```text
yⱼ = [(Iⱼ₊ − Fⱼ₊) − (Iⱼ₋ − Fⱼ₋)] / (2p)
Aⱼ = (Jⱼ₊ − Jⱼ₋) / (2p)
WA = QR
x̂ = R⁻¹ Qᵀ W y
```

W is diagonal inverse standard deviation. Add independent flat variances
with squared differencing coefficients. Freeze the [weights](../2026-12-17-residual-calibration/detector.jl)
at the nominal 2 ms LLOWFS and 10 ms SCC exposures across the sweep.
The unmeasured flat peak of 1,000 electrons per 2 ms in LLOWFS, dark rate
of 365 electrons/s and read noise of 23 electrons set relative weights only.
Fit all four coefficients jointly without regularization or training on
these skies. Average repeated groups within each slot. Ordinary estimates
are averaged over the four slots. The probe blocks each supply one part
of a single joint estimate. The separate calibration check injects +0.10
and −0.10 nm in modes 1 and 29 on a flat.

For each rotation let a, b, c, d denote the forward estimate, reversed
probe order, reversed chop order and both reversed. Unused switches
duplicate the corresponding result. Decompose the signed estimates as

```text
matched     = (a + b + c + d) / 4
probe       = (a − b + c − d) / 4
chop        = (a + b − c − d) / 4
interaction = (a − b − c + d) / 4
```

The four squares sum to the mean of the four squared estimates. The
matched component samples every state on the same time windows. It is
a counterfactual diagnostic. The odd components measure sensitivity to
read order, including their interaction. They do not identify independent
physical noise sources. Report RMS over two rotations and four skies,
including the mean square bias. Score mode 1 for LLOWFS and mode 29
for SCC. The pass count uses 0.005 nm RMS separately per sky. The signed
[trace](trace-cpu.csv) includes all modes and the forward order. Selecting
a minimum over settings gives an exploratory lower envelope.

## Verification and reproduction

Use the registered Julia 1.13.5 environments in [app](app/Project.toml)
and [amd](amd/Project.toml). The project excludes Julia 1.10 LTS.
The run used AdaptiveOpticsSim 0.4.6, AdaptiveOpticsCalibration 0.18.2,
Proper 0.4.7, AdaptiveOpticsSimPipeWireHIL 0.6.1, PipeWireAORTC 0.9.1,
KernelAbstractions 0.10.9, CUDA 6.6.0 on RTX 3080 and AMDGPU 2.13.1
on Radeon 680M. Use simulations a14fec3 and the [modal study bundle](../2026-12-17-modal-calibration/README.md).
Set CALDIR to its cal2 directory and use the installed PipeWireAO runtime.
All 44 [input hashes](../2026-12-17-modal-calibration/cal2-inputs.sha256)
and the [commands and low-flat hashes](../2026-12-17-modal-calibration/bundle.sha256)
matched. With the registered dependencies allow normal precompilation
on AMDGPU. Restricting Julia to existing caches failed at KernelState.

The serial driver below combines stages executed in persistent Julia
sessions. Use fresh scratch with at least 8 GiB available. In the measured
run the readers consumed batches as they arrived, releasing images once
all three projections completed except the first rotation for direct checks.

```sh
here=benchmarks/results/platform/2026-12-18-atmospheric-floor
work=$(mktemp -d)
export JULIA_LOAD_PATH="@:@stdlib" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
cp -r "$here/app" "$here/amd" "$work/"
printf '[ROCm_Runtime]\nlocal = true\n' > "$work/amd/LocalPreferences.toml"
for env in app amd
do
    julia --startup-file=no --project="$work/$env" -e 'using Pkg; Pkg.instantiate()'
done
julia --startup-file=no --project="$work/app" "$here/check.jl"
for backend in cu cpu amd
do
    project="$work/app"
    if [ "$backend" = amd ]
    then
        project="$work/amd"
    fi
    julia --startup-file=no --project="$project" "$here/run.jl" "$backend" \
        ../adaptive-optics-simulations "$work/raw" "$CALDIR" "$work/results"
done
```

CUDA produces the full optical series and flat calibration. CPU and
AMDGPU independently render 36 images each at four selected times
covering every direction, sky, arm and sign including zero. Require
all nodes captured in the prepared GPU optical graphs. Check image,
total flux, signed differences and the change after applying the same
inverse to the native samples. For a probe this gives a single direction's
contribution, not a full native rotation.

All backends project all 23,040 common images in Float64. Because the
weights and linear estimator are fixed, projecting before exposure
integration is equivalent to projecting afterwards. Verify both orders on
the first rotation at the reference cadences. Timing, QR and scoring run
on the host. Compare each projected batch with CPU and check every signed
estimate, summary and pass count. These are simulation checks only.
