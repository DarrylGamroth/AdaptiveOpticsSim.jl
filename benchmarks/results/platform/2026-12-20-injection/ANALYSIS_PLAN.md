# CAL2 amplitude sweep

Local AOS main e7a51dbe with pre-existing REVIEW.md, fft-pairs and
propagation-traffic changes. Use registered AOS 0.4.12 on CPU matching
rtc-main 64c4a515. Local simulations 83c846f has unrelated edits.
The three reference camera inputs and GPI2 simulation match rtc-main
df6460e. No GPU, deployment, service, or receiver commands.

Inject ±0.1, ±1, ±3 and ±10 nm of pupil RMS OPD separately in original
mirror modes 1, 2, 29 and 30. Calibrate the four-mode inverse at ±0.5 nm
on a flat. Compare flat and independent corrected pupils, signed gain,
even error, cross-talk, detector-free absolute and paired recovery.
Compare no correction, a single estimate subtraction and perfect removal
on the same pupil. Report raw annular contrast at an ideal science
focus after the main Lyot stop relative to a clear reference. Add
a zero-injection correction control to isolate background effects.
No separate IFS prescription is available. Keep signed rows, source
checks, tests and summary. No physical performance threshold.
