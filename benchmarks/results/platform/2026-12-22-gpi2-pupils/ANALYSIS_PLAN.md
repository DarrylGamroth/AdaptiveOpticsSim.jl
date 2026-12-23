# GPI2 pupil sampling

[Issue 466](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/466) asks how much the simulated correction changes when only the entrance pupil sampling changes. This is an offline instrument experiment on the production model at simulations 792be624 and AOS f5b5718a. Leave deployments, production defaults and frozen bundles unchanged.

1. Export a CPU application. For 240, 360 and 480 samples independently acquire the entire signed response, including recalculating pupil support, tip/tilt fitting and mode RMS. Keep the recipe, geometry, 24 tilts, detector, temporal filter and truncation fixed. Verify the native FFT, detector size, command order, fresh bundle identities, rank and inverse residual.
2. Check each bundle with its own static and native moving-screen gates. Drive the three production loops with paired physical disturbances on a common aperture. Record piston-removed residual RMS, tails, transient window, constraints and paired seed differences. Changing resolution can change a native random phase screen even with a fixed seed. Do not interpret native seed matching as physical pairing.
3. Time complete warmed loops with one CPU thread, then isolate FFTW and BLAS thread scaling and verify the combined choice. Record numerical sensitivity, settings and limits. No GPU, hardware, live service or deadline claim. Keep measurements separate from concurrent calibration.
4. Commit scripts and compact evidence. Review the experiment and its limitations before deciding whether a production change is warranted.

## Verification

All three independent acquisitions and qualifications passed. The first
per-process paired runs differed in the low bits of the generated screens.
The accepted replay freezes four screens before comparing samples and
checks equality of the screen hashes and incident RMS across all sizes.
The [results](README.md) include the independent scoring check, controlled
thread sweeps, operator prototype and limits. The routine setting stays at 240².
