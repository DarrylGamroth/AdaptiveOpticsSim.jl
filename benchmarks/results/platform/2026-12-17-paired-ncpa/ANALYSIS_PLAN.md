# CAL2 paired aberration recovery

Start at local main a1b692d3 in ~/workspaces/codex/AdaptiveOpticsSim.jl.
Unrelated REVIEW.md, fft-pairs and propagation-traffic changes remain.
Simulations 903a5b3 has local edits. Its optical and calibration input
hashes match the preceding study. Use Julia 1.13.5, the same app/amd
environments, captured RTX 3080 and Radeon 680M cameras and CPU reference.
This is an offline sensitivity experiment. No RTC settings or gains change.

1. Generate common corrected GPI2 pupil tracks after 128 steps of settling.
   Use seeds 31–34 only for training and 71–72 for held-out evaluation.
   Inject downstream at the CAL2 input. Keep static and 5 Hz sinusoidal
   directions distinct in both branches. Prior selected modes 1, 2, 29,
   30 span the experiment. Peak magnitudes 0.10 nm per mode are inside
   the provisional coefficient guard. Do not infer full-basis recovery.
2. Compare a flat response with an independent mean central derivative
   measured on corrected training screens. Fit all four columns before
   selecting owned outputs. Check signs, pixel order, temporal centering
   and recovery of synthetic linear camera data.
3. Use complete 2 ms low exposures and 10 ms alternating SCC states.
   Score the rolling F−U pairs against the same temporal support as their
   estimates. Compare native samples with causal block averages, and
   compare recovered static and slow harmonic coefficients over the run.
   Report delay separately. Keep clean paired differences separate from
   independent shot, dark and read noise trials with the previous
   assumed 1000 e⁻ low flat peak. Include a noisy zero-injection control.
   Require ≤5% relative coefficient error for each injected signal, and
   report leakage. Do not tune on validation tracks.
4. Check full recovery on identical exposure pairs across CPU and both
   GPUs and sample the expensive native propagation independently.
   Compare raw image error to flux-normalized error and test isolated
   complex FFT round trips at the physical 3072 and 4096 sizes. Treat
   CPU as a comparator and distinguish agreement from absolute accuracy.
   Keep reproducible scripts and compact results, discard raw scratch.

Before reading the recovery results, add one optical control. Freeze the
first corrected pupil of each test seed and measure both SCC states at that
same pupil. Compare the fixed maps against a differential map measured
on that particular pupil. The latter is an oracle for diagnosis only.
