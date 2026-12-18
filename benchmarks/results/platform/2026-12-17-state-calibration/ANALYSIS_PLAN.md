# CAL2 sensitivity to the corrected pupil and photon budget

## Objective and inputs

Offline simulation on AOS main a00fb423, ~/workspaces/codex/AdaptiveOpticsSim.jl.
Pre-existing REVIEW.md, fft-pairs and propagation-traffic edits are unrelated.
Reuse the paired study's Julia 1.13.5 environments, nominal monochromatic CAL2
cameras, GPI2 controller and response basis. Simulations 903a5b3 has local edits.
Do not change deployed controller settings. No calibrated exposure is available.

## Experiments

1. Use new independent GPI2 seeds 73 and 74 after 128 settling steps.
   Sample four complete 20 ms F/U cycles at 50 ms intervals, spanning four
   quadratures of a known 5 Hz drift. Retain every 0.5 ms sample inside
   each cycle. Keep the downstream injection and flat baseline map from
   the paired experiment. Use the identical atmosphere in each arm.
2. Measure central differences at ±0.5 nm around the unperturbed pupil
   and at a 2 ms lag. Include the time of each sample and the sign of
   each state in the response before temporal averaging. Compare with
   the same times from the other seed and the flat calibration. A
   current-pupil derivative is an oracle. No fitting on injected outputs.
3. Estimate all four modal offsets and sine/cosine terms jointly per
   camera. Judge the two owned outputs independently against 5% vector
   error per 0.10 nm peak. Compare shared observations on CPU, CUDA and
   AMDGPU. Independently check native propagation on selected samples.
4. Trace the nominal peak back to the simulator. Check image totals,
   exposure and QE units and compare with other declared simulation scales
   only where normalization permits. Test independent dark, shot and read
   noise including saturation and a zero-injection control. Retain compact
   CSV results and reproducible scripts. A simulation cannot establish
   the actual source flux, throughput or electronics calibration.

After verifying uniform-detector moments and before scoring any recovery,
also propagate independent shot and read/dark variances through the current
response inverse. Compare the predicted detector contribution with the
5% target at the mean full-well boundary. Use this only to assess the
tested estimator and exposure budget. No extrapolation through clipping.

## Evidence ledger

All four simulation steps and the analytical noise check are complete.
The [report](README.md) links the fresh traces, response comparisons,
detector moments, branch estimates and platform checks. The simulator's
unit conversion was verified. Determination of the instrument's absolute
rate remains open pending measured calibration data. No inferred rate
was adopted as a new default.
