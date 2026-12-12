# Independent propagation references

[`fields.toml`](fields.toml) contains numerical inputs and outputs from two
MIT-licensed projects. We thank their authors and contributors.

| Project and revision | Attribution | Products |
| --- | --- | --- |
| [HCIPy a4f6ce55](https://github.com/ehpor/hcipy/tree/a4f6ce55d49a2d58d9e7235edddaea9b7a20cb7c) | [Copyright © 2018 Emiel H. Por, MIT](https://github.com/ehpor/hcipy/blob/a4f6ce55d49a2d58d9e7235edddaea9b7a20cb7c/LICENSE) | Complex Fresnel and Fraunhofer fields |
| [SPECULA d36e8d20](https://github.com/ArcetriAdaptiveOptics/SPECULA/tree/d36e8d20eb541b5d32341baba696fb295116b399) | [Copyright © 2025 FabioRossiArcetri, MIT](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/d36e8d20eb541b5d32341baba696fb295116b399/LICENSE) | Complex Fresnel field and focal intensity |

The [generator](../../scripts/propagation_references.py) calls both libraries
on the CPU in double precision. It uses no AOS outputs. Normal Julia tests read
the numbers directly and need neither Python nor a network connection.

## Physical conventions

An off-center Gaussian with unequal phase slopes illuminates a 7 × 7 or
8 × 8 grid at 800 nm. Each propagation starts from the same incident field.
Each TOML vector stores one column, in order along the first Julia axis.

- The Fresnel step is 45 m with 3 mm samples, below N Δx² / λ on both
  grids. Both libraries use a periodic grid with unit padding. HCIPy uses
  one transfer sample per frequency. Divide its field by exp(ikz) to remove
  the carrier phase.
- HCIPy takes field density. Divide the input cell amplitude by Δx and
  multiply by the output pitch to recover cell amplitudes. The focal
  pitch is λf / (N Δx) for f = 1 m. Multiplication by i removes the lens
  phase.
- SPECULA places zero frequency at pixel ⌊N/2⌋ with zero-based indexing.
  An input phase ramp samples its PSF half a bin higher on each even axis.
  Divide the unnormalized intensity by N² to match unitary propagation.

The generator checks both Fresnel fields against each other and the SPECULA
PSF against the squared magnitude of HCIPy's focal field. No phase, offset
or gain is fitted. These checks cover the stated discrete sampling and
normalization. The analytic beam and direct Fourier sum tests separately
check the physical model.

## Reproduction

Use clean sibling checkouts at the revisions above and a Python environment
with both projects' dependencies. The recorded run used Python 3.13.5,
NumPy 2.5.5 and SciPy 1.18.1. From the AOS repository root, generate a
candidate and review any numerical differences before replacing the data.

```sh
candidate=$(mktemp)
PYTHONPATH=../hcipy:../SPECULA ITERAS_DISABLE_GPU=1 OPENBLAS_NUM_THREADS=1 \
    python3 scripts/propagation_references.py "$candidate"
diff -u test/reference_propagation/fields.toml "$candidate"
```
