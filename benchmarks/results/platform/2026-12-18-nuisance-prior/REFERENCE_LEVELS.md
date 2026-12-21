# What accuracy is realistic for CAL2?

**There is no verified 5 pm CAL2 requirement in the material reviewed.**
The 0.005 nm figure came from 5% of a 0.10 nm peak test signal.
That comparison is useful for a controlled injection with a known
reference. In an atmospheric test, first ask whether using the camera
improves on making no correction.

## Evidence by observable

| Source | Number and interpretation |
| --- | --- |
| CAL2 design | In the local GPI2 CAL2 Design Requirements Document R1p1, REQ-CAL2-0520 leaves contrast and wavefront error TBD. The referenced CAL2.0-Budgets.xlsx was unavailable. The [2024 project update](https://fuqiangx.github.io/publication/marois2024cal2/) describes a goal of up to 100× contrast improvement on bright stars. That ratio alone does not give a per-mode OPD tolerance. |
| Original Gemini Planet Imager | [Macintosh et al., §6, p. 9](https://w.astro.berkeley.edu/~kalas/gpi/documents/macintosh_SPIE08.pdf#page=9) specified 1 nm RMS for time-averaged static wavefront error over 4–22 cycles per aperture. [First light, Table 2](https://arxiv.org/pdf/1403.7520#page=6) used 30 nm RMS for residual non-common-path error, estimated from an internal source and mostly at low spatial frequencies. The bands and conditions differ. |
| VLT/SPHERE design | [Fusco et al., Calibration of NCPAs](https://doi.org/10.1364/OE.14.007515) proposed below 10 nm RMS over roughly 100 low modes, approximately 1 nm per mode for equal variance. This is the closest design comparison for a modal accuracy budget. |
| SPHERE/ZELDA on sky | [Vigan et al., §3.2 and Fig. 1](https://arxiv.org/pdf/1907.11241#page=4) reported about 16 nm RMS after compensation over 0–15 cycles per pupil. Response was attenuated on sky, so this is a sensor-derived residual. |
| Subaru/SCExAO LLOWFS | [Singh et al., Table 1](https://arxiv.org/pdf/1506.06298#page=11) measured on-sky closed-loop differential tip and tilt of 9.4 and 9.3 nm below 0.5 Hz. Above 0.5 Hz those residuals were 142 and 166 nm. These are pointing modes in that instrument's convention. |
| SEAL / FAST self-coherent camera | [Gerard et al., §§5.2–5.3](https://durham-repository.worktribe.com/preview/1175933/38205.pdf#page=11) measured median tip/tilt/focus WFE of 6.2 nm open and 1.6 nm closed on a stabilized bench. With simulated AO residuals the 5.5–7 cycles/pupil high-order band went from 46 to 30 nm RMS. Those are grouped residuals. |
| Space coronagraphs | [NASA's HWO deformable mirror technology goals](https://science.nasa.gov/science-research/science-enabling-technology/deformable-mirrors-in-space-key-technology-todirectly-image-earth-twins/) discuss single-digit picometer command resolution and about 10 pm per hour stability. Neither specifies the accuracy of a ground-based estimator in a 2 ms read. |

## How to use the numbers

For exploratory CAL2 tests use **1 nm per mode as a design comparison**
and consider 0.1, 1, 3 and 10 nm RMS OPD for a future isolated-mode
linearity sweep. The small signal retains continuity with the existing
study. Test the larger amplitudes offline, outside the command path.
The simulation receiver's provisional 0.2 nm coefficient guard protects
the tested command range and does not define a sensing requirement.

Always distinguish a spatial RMS over a pupil, the temporal RMS of one
coefficient, a drift peak amplitude and a detector noise standard
deviation. These mirror directions have unit pupil RMS but need not be
mutually orthogonal. To combine them, form the summed OPD map on the
illuminated pupil, remove piston and measure its RMS. Simply adding
coefficient variances can omit cross terms.

A defensible CAL2 acceptance limit needs the allowed contrast degradation
by separation and wavelength, a defined temporal band, and measured photon
and read statistics. Propagate each calibrated modal disturbance through
the science channel to translate a contrast allocation into tolerances.
For absolute recovery, compare the estimator with zero output, the
unregularized fit and the original four-mode fit on the same skies.
Report the oracle paired error separately.
