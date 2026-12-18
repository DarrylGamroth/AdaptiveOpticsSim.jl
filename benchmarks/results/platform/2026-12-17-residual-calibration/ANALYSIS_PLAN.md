# CAL2 recalibration on residual wavefronts

Starting on local main f9e1e900 in ~/workspaces/codex/AdaptiveOpticsSim.jl
with unrelated REVIEW.md and fft-pairs and propagation-traffic results.
Reuse simulations 63de441 with local edits, the verified 28 + 128 actuator
basis, and the preceding Julia 1.13.5 application environments. This is
an offline study. Keep recovered maps separate from all deployment files.

1. Verify that separate GPI2 atmospheric seeds change the corrected screens.
   Discard 128 fast frames per seed. Use 31–34 only for training and 71–72
   only for validation. Do not tune on held-out observations. Record input
   RMS, corrected RMS, and upstream clipping.
2. Measure complete four-sample LLOWFS exposures and alternating 20-sample
   SCC exposures with the physical optics. Pair each exposure after priming
   with the previous opposite state. Use a 1000-electron flat LLOWFS peak
   with shot, dark, read noise and saturation per complete exposure.
3. Predict mean piston-removed least-squares pupil coefficients for the
   owned rows. Fit a centered regularized linear map with a dense runtime
   product. Select regularization by leaving out whole training tracks.
   Compare with the frozen flat fit and a zero prediction. Measure
   coefficient and physical residual errors and receiver excursions.
4. Replay independent measured tracks on CPU, CUDA and AMDGPU. Check raw
   optics independently on each backend, capture on both GPUs, numerical
   agreement of maps on identical inputs, and conditional feedback against
   open loop. Keep correction disabled if any configuration fails 5% recovery
   or the 0.2 nm command guard. Report sampling and hardware limitations.
   Keep results, scripts, and model weights. Temporary raw frames can go.

Follow-up diagnostic after the empirical fit selected the largest penalty
on both branches. Use the existing ±2.5 nm response D to prescribe
sensitivity. Estimate the variance of each owned coefficient and the
mean and covariance of the remaining pixel residual X − D A from the
four training seeds. Include detector variance with unit weight. No
validation observations enter coefficient fitting or penalty selection.
Report the same two held-out results as exploratory. Do not select more
variants on those results.
