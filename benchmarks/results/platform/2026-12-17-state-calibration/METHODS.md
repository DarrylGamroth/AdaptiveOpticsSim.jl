# CAL2 response and count-rate experiment

Start from [the paired study](../2026-12-17-paired-ncpa/README.md).
The [plan](ANALYSIS_PLAN.md) identifies source revisions and selection
criteria. This is offline numerical replay. No RTC gains, thresholds or
configuration files change.

## Atmospheric sensitivity

The captured production GPI2 model drives the same numerical controller.
Discard 128 fast frames, then retain 344 consecutive corrected OPDs for
each of seeds 73 and 74. Both are new to these tests. From each series
take four windows of 40 samples starting at indices 5, 105, 205 and 305.
The first four samples supply a 2 ms lag. Each subsequent window starts
50 ms later, a quarter period of the 5 Hz signal. These are 80 ms of
integration spread over 170 ms. Skip gaps completely. There is no
rolling subtraction between separate windows.

[Acquire](acquire.jl) paired propagated intensities on an unchanged
corrected OPD and on that OPD plus the earlier four-mode injection.
Modes 1 and 29 carry static +0.10 and −0.10 nm. Modes 2 and 30 carry
−0.10 sin(10πt) and +0.10 cos(10πt) nm, evaluated at the midpoint of
each 0.5 ms step. Every optical probe uses an independently rendered
positive and negative 0.5 nm poke around the unperturbed OPD. Their
difference gives one column of the local derivative per nm. This
diagnostic assumes the true residual, the same atmosphere for the two
arms and a known drift frequency. A live sensor lacks these advantages.

For each camera independently, solve the following forward model for
four DC, four sine and four cosine coefficients. Dₖ is the derivative
matrix for sample k and its actual camera state. Each exposure has
n samples. For SCC subtract a full 10 ms U exposure from the preceding
10 ms F exposure. For LLOWFS use one 2 ms exposure at a time.

```text
δIₖ ≈ Dₖ [c₀ + cₛ sin(ωtₖ) + c꜀ cos(ωtₖ)]
Aₑ  = ∑ₖ [Dₖ, Dₖ sin(ωtₖ), Dₖ cos(ωtₖ)] / n
A_low = stack(Aₑ)                      (40 integrated images)
A_scc = stack(A_F − A_U)               (4 disjoint pairs)
```

[Build four designs](design.jl) with the current unperturbed pupil,
that pupil four fast steps earlier, the other atmosphere at the same
time, or the nominal flat. Lag only the derivative. The exposure timing,
state sign, signal phase and observations do not change. All four fits
use an unweighted Float64 thin SVD with all 12 parameters retained. The
stored Float32 inverse keeps modes 1 and 2 for LLOWFS and 29 and 30 for
SCC. This is a batch estimate at a known frequency. It differs from
the earlier fixed inverse followed by harmonic regression. Different
sampling and seeds also preclude a direct before/after comparison.

[Recovery](recovery.jl) reports the error norm across DC, sine and cosine
per mode. For noise trials, average the squared norms over eight draws
before taking the square root. Divide by 0.10 nm for relative error.
The preselected 5% criterion corresponds to 0.005 nm. A null compares
two independent noise realizations without injection. It shares one
baseline draw with the signal case. Null scores express false signal in
units of the injected peak. In the CSV files, output 1 is static and
output 2 is drifting within each camera. No sky or mode pooling.

## Detector units

The sibling simulations checkout documents the peak normalization in
`cal2/NOISY_LLOWFS_COMPARISON.md` and applies it in
`tools/compare-cal2-noisy-loop.jl`. Let p be the expected photoelectrons
in the brightest flat LLOWFS pixel over 2 ms and I the modeled pixel
power. Use a fixed scale r = p / (0.002 max(I_flat)) for both cameras.
The expected signal in a pixel is r Δt I. No exposure is renormalized.
Use QE = 0.8 only to interpret the detected charge, giving the implied
detector-plane photon rate ∑ r I / QE. This does not determine incident
stellar flux or transmission through the telescope.

The [source hashes](rate-inputs.sha256) cover the satellite simulator's
illustrative low-order zero point, magnitude and QE, including local
unpublished profile files. The LLOWFS model integrates over its reference
power in `tools/satellite_spots/pointing.jl` and uses the magnitude law
in `tools/satellite_spots/conditions.jl`. Apply the implied integrated
photon rate to this experiment's nominal 224 × 224 flat. Only the
LLOWFS reference level is transferred. Keep the paired study's relative
SCC throughput. The separate satellite SCC zero point, and the input
photon rate in the SPECULA comparison configuration, have different
reference definitions. Neither is used as an absolute calibration.

[Detector checks](radiometry.jl) compare uniform samples with the expected
mean and variance at each assumed peak. The prior counter-based sampler
uses a normal approximation for Poisson means ≥30. [Noise trials](exposures.jl)
add dark current at 365 e⁻/pixel/s, clip charge at 33,000 e⁻, subtract the
expected dark pedestal and add 23 e⁻ RMS read noise once per exposure.
Random streams differ across arms, cameras and seeds. Reuse the same
keys across brightness levels. [The noise budget](noise.jl) propagates
independent variances through the exact stored current-pupil map.
Brightness factor f scales the calibrated variance to S/f + R/f², with
S from signal shot noise and R from dark and read noise. The reported
boundary is where the brightest expected pixel in either arm reaches
full well including dark. This is an optimistic pre-clipping calculation.
Stochastic clipping begins earlier. The result depends on this estimator,
noise model, camera and sampling pattern.

## Reproduction

Use the [paired study environments](../2026-12-17-paired-ncpa/METHODS.md),
including the same CALDIR, APP, AMD and PipeWire prefix. Julia 1.13.5,
CUDA.jl 6.6.0, AMDGPU.jl 2.13.1, Proper.jl 9df4ed4 and simulations
903a5b3 were used. Julia 1.10 LTS is excluded by the project. The
simulator inputs match the [modal study hashes](../2026-12-17-modal-calibration/cal2-inputs.sha256).
The optional satellite files are needed only to audit the assumptions.
The experiment uses the recorded constants in radiometry.jl.

The driver consolidates the stages run in persistent Julia processes.
Use an empty shared directory with at least 3 GiB available for the
temporary optical derivatives, projections and detector draws. Retain
the CSV results and discard scratch after checking them.

```sh
here=benchmarks/results/platform/2026-12-17-state-calibration
work=$(mktemp -d)
export JULIA_LOAD_PATH="@:@stdlib" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
julia --startup-file=no --project="$APP" "$here/check.jl"
for backend in cu cpu amd
do
    project="$APP"
    if [ "$backend" = amd ]
    then
        project="$AMD"
    fi
    julia --startup-file=no --compiled-modules=existing --project="$project" \
        "$here/run.jl" "$backend" ../adaptive-optics-simulations \
        "$work/raw" "$CALDIR" "$work/results"
done
```
