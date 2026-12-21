# Regularizing CAL2 mirror leakage

On AOS main bcbbbd94 in ~/workspaces/codex/AdaptiveOpticsSim.jl, use the
registered AMDGPU project of the atmospheric floor study and its original
camera paths. Simulations main 83c846f has local changes. The original
input checksums match except the differential calibration selector as
in the previous study. REVIEW.md and the two unrelated benchmark
directories were already modified or untracked.

## Test design

Does a penalty based on upstream residuals reduce absolute estimation
error and noise amplification compared with free nuisance coefficients?
Retain the four unpenalized targets. Freeze the previous eight highest
overlap and eight highest leakage directions and the first 16 in mirror
order per sensor. Compare each free fit with a diagonal and a full
second-moment prior. Include the four-mode estimator and the error of
always returning zero for context. Avoid tuning to the evaluation skies.

Use corrected GPI2 pupils from eight independent training skies 97–104,
with upstream detector seeds offset by 1000. Project the piston-removed
residual onto targets and nuisance directions jointly on the pupil.
Estimate the second moment around zero in nm² at sample cadence for drift
and on window means for static recovery. Keep the prior mean at zero and
scale detector variance consistently. Test closed-form fixtures, nuisance
correlation, limiting cases and independent propagation of noise.

Use fresh skies 105–108 for evaluation, with the previous sampling and
injections, two windows and 16 sample times per window. Evaluate false
signal, absolute and paired errors, noise gain, predicted errors with
detector variance and variation by sky. Use the same simulated camera
model, with assumed electron scale. No on-sky acceptance threshold.
Distinguish literature values by observable, optical path, time scale
and evidence. No controller or hardware changes.

Use captured AMDGPU for all upstream tracks and atmospheric images.
Check independent CPU optical renders at one sample per sky, and CPU
and AMDGPU projection of all images and noise variances. Retain scripts,
training statistics and compact signed results. Discard temporary images.
