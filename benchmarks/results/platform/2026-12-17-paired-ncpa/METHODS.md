# Reproducing paired CAL2 recovery

See the [analysis plan](ANALYSIS_PLAN.md) for source revisions, initial
working tree, acceptance criteria and assumptions. The versions and
calibration bundle are those of the [preceding experiment](../2026-12-17-residual-calibration/README.md).
Use the sibling simulations checkout at 903a5b3 with the same optical
and calibration inputs and Proper.jl 9df4ed4. Julia 1.13.5, CUDA.jl
6.6.0 and AMDGPU.jl 2.13.1 were used. The package requires Julia 1.13,
excluding the older LTS. No RTC or instrument parameters changed.

## Paired inputs

Use the production GPI2 camera, controller and clipping rules from the
previous experiment. Retain 320 consecutive 0.5 ms samples on each test
track after 128 settling steps. Use a single common CUDA realization.
[LLOWFS and SCC](acquire.jl) receive both the original pupil and a second
copy with an additional OPD downstream of the fast loop. No CAL2 command
is fed back. The only difference between the clean arms is that OPD.
The detector-noise trials give each arm its own random stream.

[Injection](input.jl) uses physical tweeter response columns 1, 2, 29
and 30 of the 28 + 128 calibration. Each direction is normalized to 1 nm
RMS on the illuminated pupil after piston removal. The coefficients in
nm at each sample midpoint t in seconds are

```text
a(t) = 0.10 × [1, −sin(10πt), −1, cos(10πt)]
```

The first two are the low-order outputs and the last two are SCC outputs.
[Check the rounded injection](injection_check.jl) by fitting the actual
difference of the two Float32 graph inputs, restricted to the pupil,
against all four piston-removed directions using a Float64 QR solve.

[Calibration](calibrate.jl) averages a central difference of the low
and simultaneous F−U images on corrected pupils at retained steps
1, 11, 21 and 31 of each training seed. The poke size is ±2.5 nm.
The flat comparator uses the original interaction columns. Each camera
fits all four directions with an SVD pseudoinverse at relative cutoff
10⁻⁴ and retains only its two owned rows. This deliberately restricted
problem asks whether those four signals can be identified. It does not
test all 156 coordinates. [Frozen controls](frozen.jl) repeat a static
four-component probe on the first corrected pupil per test seed. The
extra map uses central differences at ±0.5 nm on that very pupil. Only
this diagnostic has access to the held-out operating point.

## Time and noise

Average intensities over 2 ms for LLOWFS and 10 ms per alternating
fringed (F) or unfringed (U) SCC state. Subtract the paired images, then
form F₁−U₂, F₃−U₂, F₃−U₄ and so on. A reused exposure has exactly the
same noise in both pairs. The [detector](../2026-12-17-residual-calibration/detector.jl)
uses a 1,000 e⁻ flat low peak in 2 ms, a common rate, dark current of
365 e⁻/pixel/s, 23 e⁻ RMS read noise, 33,000 e⁻ full well and subtraction
of expected dark charge. AOS uses a normal approximation at ≥30 expected
electrons. Noise is drawn on the host after integration. Each of eight
trials also compares two independent baseline reads with no injection,
sharing one of them with the signal trial. The trials measure sensitivity
to detector noise on two atmospheres. They are not 16 independent skies.

[Recovery](recovery.jl) applies the Float32 spatial inverse, then a
matrix of trailing rectangular averages and temporal regression weights,
on the selected backend. Use the same window on truth and report delay
to its center from the end of the last exposure. A single SCC pair has
20 ms support and 10 ms delay. A width of 15 uses 16 unique states with
half-weight at the two endpoints. Neighboring estimates are correlated.

The offline harmonic fit uses a constant, sine and cosine averaged over
each native exposure or pair. The known 5 Hz frequency is fixed. Fit all
three terms jointly because the record covers only 0.8 cycles. Score the
Euclidean error of all three coefficients divided by 0.10 nm, including
leakage into the two undriven components. This avoids dividing by a nearly
zero mean of a drifting signal. For the null it gives a false signal in
units of the injected peak. Average squared errors across detector trials
before taking the square root. Window errors are relative to the norm of
the corresponding averaged truth. The null has no relative window error.

## Execution

Set APP, AMD, CALDIR, the PipeWire prefix and ROCm paths as in the parent
study. CALDIR contains commands.fits, interaction.fits and low-flat.fits.
Run in order with shared scratch. The driver consolidates the steps run
in persistent processes. Raw Float32 exposures and per-trial tables are
reproducible intermediates in scratch. Keep the CSV results.

```sh
here=benchmarks/results/platform/2026-12-17-paired-ncpa
work=$(mktemp -d)
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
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
