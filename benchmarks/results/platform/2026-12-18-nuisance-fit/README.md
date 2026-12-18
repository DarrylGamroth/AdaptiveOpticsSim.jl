# Does fitting overlapping mirror modes improve CAL2 recovery?

**Keep the four-mode baseline for now.** A joint fit rejected isolated
mirror errors on a flat pupil. On independent corrected skies, even the
lowest clean absolute error was 0.703 nm for a 0.10 nm injection. The larger
fits can also amplify detector noise or distort the signal of interest.
The earlier 0.005 nm comparison level is 5% of this test injection.
It has no established status as a CAL2 instrument requirement.

[Methods and reproduction](METHODS.md) · [Analysis plan](ANALYSIS_PLAN.md) · [Sign reversal](../2026-12-18-remainder-response/README.md)

## Recovery on independent skies

These are RMS errors in nm of estimated OPD, including bias. Use the
window mean for the static signals and individual samples for 5 Hz
drift. **Clean** includes the changing atmosphere and upstream loop.
**Paired** subtracts a simultaneous zero-injection replay available only
in simulation. **With noise** combines clean error and conditional
detector variance. The photon rate remains an assumption.

| Sensor and signal | Nuisance selection | Clean | Paired | With noise | Worst sky, clean |
| --- | --- | ---: | ---: | ---: | ---: |
| LLOWFS static | None | 305.95 | 0.0180 | 305.95 | 566.76 |
| | 8 by overlap | 188.48 | 0.1184 | 188.49 | 323.87 |
| | 16 in mirror order | 187.81 | 0.1222 | 187.82 | 292.13 |
| LLOWFS drift | None | 338.92 | 0.0240 | 338.95 | 574.00 |
| | 8 by overlap | 247.50 | 0.0743 | 247.62 | 408.53 |
| | 16 in mirror order | 234.93 | 0.0784 | 235.06 | 388.50 |
| SCC static | None | 0.814 | 0.00336 | 4.827 | 1.253 |
| | 8 by overlap | 0.703 | 0.00346 | 4.901 | 0.991 |
| SCC drift | None | 3.420 | 0.00319 | 6.386 | 5.356 |
| | 8 by leakage | 2.331 | 0.00567 | 21.184 | 3.567 |

* **LLOWFS** saw less atmospheric contamination with the first 16 other
  modes, but the paired static error then exceeded the signal itself.
  Even the baseline returned 305.94 nm RMS at zero static injection.
  These are spurious estimator outputs. The actual mean upstream
  residual RMS ranged from 51.0 to 56.0 nm per sky.
* **SCC static** improved on three of four skies with eight modes by
  overlap. On sky 94 the clean error rose from 0.219 to 0.235 nm. The
  lowest predicted error with noise was 4.8257 nm with one mode by
  overlap, just 0.0009 nm below baseline. This small difference offers
  little basis for changing the calibration.
* **SCC drift** improved on all four skies in clean absolute error with
  eight modes by leakage. Detector RMS rose from 5.39 to 21.05 nm and
  paired error rose from 0.00319 to 0.00567 nm. Every augmented fit had higher
  predicted error with noise for drift.

The [full results](recovery.csv) cover 14 fits per sensor. These are
descriptive comparisons on four new skies, with two consecutive windows
each. The [signed estimates](trace.csv) and [window scores](windows.csv)
preserve the underlying variation. The simulations include upstream
command clipping. They use simultaneous camera states, instantaneous
pupils and an exact flat reference. Operational chopping and calibration
errors could alter these results.

## Which directions matter?

The [rankings](ranking.csv) use the archived ±2.5 nm calibration alone.
Leakage ranks the false two-output estimate for 1 nm applied. Overlap
ranks alignment with the entire four-column whitened response. The
largest LLOWFS leak was mode 297 at 7.31 nm/nm. The highest overlap
was mode 46 at 0.988, with only 0.090 nm/nm of leakage. On SCC the
corresponding leaders were modes 25 and 21.

[Remeasuring](remeasured.csv) the 129 LLOWFS and 111 SCC selected columns
at ±0.5 nm left the largest leaks unchanged in identity within each set.
The median relative column change was 0.032% and 1.99% respectively,
with maxima of 0.169% and 17.16%. No atmospheric scores entered either
ranking. The smaller probes only covered shortlisted directions.

### Conditioning and noise amplification

Each fit has four shared columns plus the specified nuisance columns.
These are [whitened condition numbers and target noise gains](conditioning.csv).
Gains compare single-read standard deviations on the flat, separately
for each target. Values above one indicate more noise.

| Sensor | Selection | κ₂ | Static gain | Drift gain |
| --- | --- | ---: | ---: | ---: |
| LLOWFS | None | 11.5 | 1.00 | 1.00 |
| | 8 by overlap | 77.6 | 1.65 | 1.63 |
| | 64 by overlap | 813.6 | 6.49 | 6.40 |
| | 64 by leakage | 99.3 | 1.12 | 1.12 |
| SCC | None | 37.1 | 1.00 | 1.00 |
| | 8 by overlap | 358.9 | 1.02 | 3.80 |
| | 8 by leakage | 76.0 | 1.06 | 3.97 |
| | 64 by leakage | 664.1 | 4.72 | 15.75 |

All joint designs had full numerical rank. The largest entrywise
deviation from the desired linear response was 2.64 × 10⁻¹⁴ or less.
The difference between SCC static and drift gains shows why a global
condition number alone cannot predict the noise cost of a specific row.

## Numerical checks

All 124 regression checks passed. The captured AMDGPU optical graphs
produced 1,152 atmospheric camera images. CPU and AMDGPU projected
all images through all fits. The [maximum absolute estimate difference](parity.csv)
was 2.15 × 10⁻¹¹ nm and the largest relative variance difference was
2.86 × 10⁻¹⁴. The highest modeled mean pixel charge was 4,421 electrons
against a 33,000 electron well. The model assumes 1,000 electrons at
the 2 ms LLOWFS flat peak. A matching measured flat, dark and conversion
gain are still missing.

Independent [native renders](native.csv) on CPU and AMDGPU covered the
flat checks and one atmospheric state per sky, including zero, static
and drift. Across these checks the largest relative image and flux
differences were 2.59 × 10⁻⁶ and 2.60 × 10⁻⁶ respectively. The largest
absolute estimate difference was 0.00244 nm and the largest paired
difference was 0.00191 nm, both with 64 nuisance modes. The paired
difference stayed below 0.00050 nm on the baseline and both eight-mode
selections. [Known signals on the flat](flat.csv) were recovered within
0.00079 nm by every fit. These checks sample optical precision and do
not establish a general error bound.

The [isolated nuisance challenge](challenge.csv) shows why an accurate
linear inverse is insufficient. For a ±1 nm injection, the largest norm
of the two spurious outputs across both signs and devices fell from
7.307 to 0.00123 nm for LLOWFS mode 297 and from 0.946 to 0.00190 nm
for SCC mode 25 when that one direction was fitted. At ±0.1 nm the
corresponding residuals were below 0.000033 and 0.00045 nm. Small
residuals here include finite precision and nonlinear response.

No deployed settings or package algorithms changed. A useful next test
would weaken the nuisance constraints with a penalty set from separate
upstream residual statistics. Compare with these same controls on fresh
skies, requiring improved absolute recovery without sacrificing the
injected response or paying a larger noise penalty.
