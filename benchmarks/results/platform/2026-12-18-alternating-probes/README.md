# Can alternating mirror probes measure CAL2 sensitivity?

**Keep this estimator offline.** On two fresh simulated skies, all 56
sequential cases missed the 0.005 nm RMS target on zero injection,
recovery without detector noise and recovery with noise. A ±2.5 nm probe
gave a good directional derivative on a flat. During operation the two
signs sampled different atmospheric residuals. Even removing this delay
in the simulation left a substantial mismatch with the flat response.

## Recovery

Each entry gives the range across two skies and both probe orders, in nm
RMS, at the longest tested window. Zero injection uses the same estimator
and timing as the corresponding recovery. The target amplitude is 0.10 nm.

| Camera and task | Window | Clean zero | Clean error | Noisy error |
| --- | ---: | ---: | ---: | ---: |
| LLOWFS static | 200 ms | 1.44–18.66 | 1.43–18.67 | 3.98–19.35 |
| LLOWFS drift | 160 ms | 13.33–21.38 | 13.34–21.38 | 15.30–21.11 |
| SCC static | 200 ms | 0.38–8.73 | 0.41–8.66 | 34.52–83.01 |
| SCC drift | 160 ms | 2.27–10.61 | 2.22–10.51 | 2.25–10.12 |

The best sequential clean zero across **all** windows was 0.380 nm,
76 times the target. These outputs describe estimator error. Large
estimates outside the calibration range do not imply real mirror motion.
The assumed photon rate remains unmeasured.

## What failed?

* **Probe response on a flat.** All 12 [directional secants](flat.csv)
  agreed with ±0.5 nm differences within 0.123%. This does not guarantee
  recovery of four coefficients. In the separate flat static test,
  SCC missed by 0.0244 nm with only one probe direction at 40 ms.
  After one full rotation at 160 ms the error was 0.000788 nm.
* **Delay between signs.** Compared with measuring both signs at each
  atmospheric state, median [relative error in the secant](sensitivity.csv)
  was 132 times the control norm for LLOWFS and 63 times for SCC.
  Reversing order flips this difference by construction. SCC needs
  40 ms per derivative and 160 ms to probe all four directions.
* **Reference mismatch.** The median relative error of the flat secant
  against the simultaneous control was 0.853 for LLOWFS and 1.000 for SCC.
  Of 28 simultaneous cases only the 200 ms static LLOWFS fit on sky 88
  passed the clean null and recovery criteria. Its clean error was
  0.00457 nm versus 10.05 nm on sky 87. No noisy case passed, even with
  twice the photon budget. Subtracting the exact same-sky null helps,
  but that null is unavailable to an operating estimator.

These findings apply to this four-mode linearization and cadence. The
[methods](METHODS.md) specify exposure order, controller clipping,
assumed detector characteristics and the limits of downstream injection.
No deployed calibration or controller changed.

## Numerical checks

All 86 analytic checks passed. At [native optical samples](native.csv)
the largest relative error against CPU was 1.06 × 10⁻⁵ in intensity,
9.36 × 10⁻⁶ in flux, 0.115% in the small injection differences and
0.0213% between signed probe responses.

In a [Float32 pilot](projection-pilot.csv), the 40 ms SCC reverse fit
on sky 87 differed by 0.0106 nm between CPU and AMDGPU. Reproduce the
pilot by passing P and Float32.(data.Y) to estimates in project_probes.
The final reduction widens the same stored weights and keeps the
demodulated observations in Float64. It reuses the original images.
The largest clean estimate difference relative to CPU fell to
2.39 × 10⁻¹¹ nm on AMDGPU and was 2.96 × 10⁻¹² nm on CUDA.
[All 84 decisions per backend](parity.csv) agreed on the common CUDA
optical sequence. See [CPU](scores-cpu.csv), [CUDA](scores-cu.csv)
and [AMDGPU](scores-amd.csv) for complete scores.
