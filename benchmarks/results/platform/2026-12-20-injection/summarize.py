"""Validate the signed pairs and pool errors before taking ratios."""
import csv
import math
import statistics
import sys
from pathlib import Path


def rms(values):
    return math.sqrt(statistics.mean(x*x for x in values))


def summarize(folder):
    with (folder / "signed.csv").open() as source:
        samples = list(csv.DictReader(source))
    assert len(samples) == 384
    data = {}
    for row in samples:
        seed, mode, inner, outer = (int(row[k]) for k in ("seed", "mode", "inner", "outer"))
        h = float(row["nm"])
        key = seed, mode, h, inner, outer
        assert key not in data
        x = {k: float(v) for k, v in row.items()}
        assert all(map(math.isfinite, x.values()))
        assert math.isclose(x["absolute_nm"] - x["null_nm"], x["paired_nm"], abs_tol=1e-9)
        assert math.isclose(math.hypot(x["paired_nm"] - h, x["crosstalk_nm"]),
                            x["paired_error_norm_nm"], abs_tol=1e-10)
        data[key] = x
    with (folder / "null.csv").open() as source:
        controls = list(csv.DictReader(source))
    nulls = {}
    for row in controls:
        key = tuple(int(row[k]) for k in ("seed", "inner", "outer"))
        assert key not in nulls
        control = {k: float(v) for k, v in row.items()}
        assert all(map(math.isfinite, control.values()))
        assert min(control[k] for k in ("uncorrected", "corrected", "peak_ratio", "flux_ratio")) > 0
        if key[0] == 0:
            assert control["offset_rms_nm"] == 0
            assert control["uncorrected"] == control["corrected"]
        nulls[key] = control
    assert len(nulls) == 12
    with (folder / "summary.csv").open("w") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(("seed", "mode", "amplitude_nm", "inner", "outer", "odd_gain",
                    "even_nm", "axis_rmse_nm", "paired_axis_rmse_nm",
                    "vector_rmse_nm", "paired_vector_rmse_nm", "crosstalk_rms_nm",
                    "uncorrected", "corrected", "paired_corrected", "perfect",
                    "ratio", "paired_ratio"))
        for seed in (0, 109, 110):
            for mode in (1, 2, 29, 30):
                for a in (0.1, 1, 3, 10):
                    for lo, hi in ((2, 4), (4, 6), (6, 10), (2, 10)):
                        pair = [data[seed, mode, h, lo, hi] for h in (-a, a)]
                        minus, plus = pair
                        assert plus["perfect"] == minus["perfect"]
                        assert plus["null_nm"] == minus["null_nm"]
                        control = nulls[seed, lo, hi]
                        assert control["uncorrected"] == plus["perfect"]
                        assert control[f"mode{mode}_nm"] == plus["null_nm"]
                        gain = (plus["paired_nm"] - minus["paired_nm"]) / (2*a)
                        even = (plus["paired_nm"] + minus["paired_nm"]) / 2
                        errors = [rms(x[k] - x["nm"] for x in pair)
                                  for k in ("absolute_nm", "paired_nm")]
                        assert math.isclose(errors[1], math.hypot(a*(gain-1), even),
                                            abs_tol=1e-12)
                        norms = [rms(x[k] for x in pair) for k in
                                 ("error_norm_nm", "paired_error_norm_nm", "crosstalk_nm")]
                        contrast = [statistics.mean(x[k] for x in pair) for k in
                                    ("uncorrected", "corrected", "paired_corrected", "perfect")]
                        assert min(contrast) > 0
                        w.writerow((seed, mode, a, lo, hi, gain, even, *errors, *norms, *contrast,
                                    contrast[1]/contrast[0], contrast[2]/contrast[0]))


if __name__ == "__main__":
    summarize(Path(sys.argv[1]))
