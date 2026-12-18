# CAL2 image prediction from the GPI2 fast loop

[Plan](ANALYSIS_PLAN.md) · [Previous telemetry study](../2026-12-18-telemetry-sensitivity/METHODS.md)

## Causality

Use the generated GPI2 production graph with independent atmospheric seeds
81–86 and detector seeds 1081–1086. Settle each loop for 128 samples, retain
eight additional samples for lags, then use 200 consecutive 0.5 ms samples.
The [controller](../2026-12-17-modal-calibration/upstream.jl) records the
Pyramid residual rₖ from the calibrated pixels, before gain and integration.
It also records cₖ, the physical woofer, tweeter and steering commands after
clipping that were submitted at the **end of step k−1**. This preserves
the command delay. The estimator assumes zero additional processing latency.

Predict integrated unperturbed images at the end of each exposure. Average
the following feature groups over precisely the contributing sample times.
LLOWFS uses four samples. Each SCC arm uses twenty. Fringed and unfringed
predictions use their own 10 ms windows, then form F − U. The target is
the hypothetical exposure without the downstream CAL2 aberration.

| Predictor | Feature groups at sample k |
| --- | --- |
| mean | training mean image per arm |
| current | rₖ |
| history | rₖ, rₖ₋₄, rₖ₋₈ |
| commands | history plus cₖ and cₖ − cₖ₋₈ |

No delay taps cross a simulation restart. No simulated true wavefront is
available to the predictor. Only the simulation of the detector images and
the independent sensitivity control require those wavefronts.

## Fit

Use only unperturbed skies 81–84. Each camera has its own linear model
with 200 training images for LLOWFS or 20 for each SCC arm. Center each
group and divide by its RMS Euclidean norm over training samples. Omit
constant features. Choose the ridge penalty independently for each model
and arm by leaving one complete training sky out at a time. Minimize total
squared validation image error before clipping over 0.01, 0.1, 1, 10 and
100. Recompute centering and scaling in each fold.

With samples in columns, X the stacked standardized features, Y the training
images, g the number of groups and J the matrix of uniform mean weights,
the prediction in [predict.jl](predict.jl) is

```text
C = (XᵀX + g λ I)⁻¹ Xᵀ X_test
Ŷ = Y (J + C − JC)
```

Here J has the appropriate rectangular or square shape for each term.
Use a Cholesky solve and evaluate the validation loss from YᵀY. Floor
negative predicted intensities at zero before forming the signed chop.
This offline dual form retains the training images. No model or settings
are installed into an RTC.

## Recovery and controls

Skies 85 and 86 span opposite 100 ms halves of the injected 5 Hz period
without bridging the boundary. Use the previous study's probe directions,
0.10 nm amplitudes, derivative integration, 20–100 ms static prefixes
and 20–80 ms trailing drift fits. The detector model assumes the same
1,000 e⁻ peak in a 2 ms LLOWFS flat and eight trials per condition. No
measured flat, dark or conversion gain was provided.

To isolate reference error, give **every** method the exact time-varying
sensitivity from simulated ±0.5 nm probes. Use identical diagonal weights
based only on the training mean. The matched control subtracts a noiseless
perfect reference. All methods share the same science images and noise
draws. Each exposure contributes one read, and a chopped measurement has
two reads. Apply the linear projection Pᵀ separately to the science signal
and the reference residual, then add them. For any read y and actual
baseline b this is exactly Pᵀ(y − b) + Pᵀ(b − b̂) = Pᵀ(y − b̂).
At zero injection the clean estimate is the projection of b − b̂ alone.

In the score tables, clean and noisy errors are RMS over available endpoints
and, for noisy trials, detector draws. The clean and noisy null columns
measure false signal with zero injection. The noise standard deviation
uses the true signal intensity to propagate detector covariance, without
changing the predictor or inverse. Noisy estimates use only eight draws.
The windows overlap and the two held-out skies are a small sample.

## Verification

The captured CUDA graph supplies the common optical sequence. CPU and
AMDGPU independently render sample 1 of both LLOWFS and fringed SCC
and sample 21 of unfringed SCC on sky 85, including all four derivative
directions. On every backend the detector library multiplication and
pixel projection use Float64, including widening the common stored
Float32 projection weights. Check both against host Float64. The ridge
fit, draws, QR, covariance and small time-domain solves run on the host.
GPU scalar indexing is disabled. This is a numerical experiment only.

Use the [previous Julia environments and calibration bundle](../2026-12-18-telemetry-sensitivity/METHODS.md).
The driver combines stages exercised in persistent processes. Use a fresh
scratch directory with at least 2 GiB free. Run in the listed order for
serial reproduction.

```sh
here=benchmarks/results/platform/2026-12-18-reference-history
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
