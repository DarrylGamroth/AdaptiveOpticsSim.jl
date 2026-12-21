# CAL2 response to the orthogonal remainder

AOS main 16ea3ab6, ~/workspaces/codex/AdaptiveOpticsSim.jl, simulations
a14fec3. REVIEW.md and the fft-pairs and propagation-traffic results are
pre-existing changes. Reuse the registered [floor study environments](../2026-12-18-atmospheric-floor/METHODS.md)
and command maps. This offline analysis changes no production calibration.

## Design

Distinguish linear leakage, even response and higher odd response in
the remainder isolated by the [three replays](../2026-12-18-modal-leakage/README.md).
Regenerate the four corrected GPI2 sequences on the Radeon with unchanged
seeds, detector, saturation, timing and feedback. Hold the same pupils
for all comparisons. Repeat the piston-removed QR fit on the four mirror
directions. Perturb about the physical flat with only the complementary
field. Use the same simultaneous unprobed LLOWFS and SCC estimators.
No CAL2 detector draws, additional aberrations or sequential switching.

* Primary signed amplitudes ±1 and ±1/2. Also render ±1/8 and ±1/16 to
  check the local slope. Test the effect of halving the scale on the odd
  slope and on even curvature. A sign change alone cannot rule out a cubic
  response. Report the sensitivity of the linear estimate to the smaller
  step and to numerical differences between native renders.
* Keep both 160 ms windows per sky and the same 16 instantaneous samples
  in each. Decompose before averaging. Retain signed responses in all
  four modes. Report RMS of window means for LLOWFS mode 1 and SCC mode 29
  and inspect each sky, with alternating subsets to check sampling.
* Require capture on both GPUs, full CUDA optical replay and common-image
  CPU, CUDA and AMDGPU projections. Independently render both signs of
  every amplitude on CPU and AMDGPU at one selected time per sky. Compare
  native intensity, flux, signed terms, flat control and the previous
  positive full-scale remainder. Validate on analytic response polynomials.
* Retain compact measurements and code. Discard raw images and temporary
  environments after verification. Four simulated skies cannot establish
  hardware accuracy or justify deploying a new inverse.
