# Predicting the unperturbed CAL2 detector image

Start from AOS main 78fca23d in ~/workspaces/codex/AdaptiveOpticsSim.jl.
REVIEW.md, fft-pairs and propagation-traffic were already present. Use the
same calibration, Julia projects, simulation inputs and detector model as
the telemetry study. No change to deployed instruments or control gains.

1. Train only on skies 81–84. Test on 85–86 with the same opposite
   half-periods, separate 0.10 nm static and 5 Hz drift injections and
   five 20 ms cycles per sky. Keep eight samples before each track.
2. Fit detector images directly, separately per camera and chop state.
   Compare a training mean, current measurement, measurement history
   and measurement plus applied mirror history. Select ridge penalties
   by leaving out complete training skies. Use no future samples and
   never use a test image to fit, select or weight a predictor.
3. Compare the unperturbed image residual, false signal with no injection,
   and static and trailing drift errors against a matched reference.
   Use common weights and the true sensitivity as an optimistic control
   to isolate reference error. Report noisy and clean estimates separately.
   The criterion is 0.005 nm RMS per seed, branch, window and experiment.
4. Run the shared optical sequence on captured CUDA graphs and repeat
   prediction and reconstruction on CPU, CUDA and AMDGPU. Validate
   selected native images on all three. Keep the separate differential
   optics handoff CPU-only.
