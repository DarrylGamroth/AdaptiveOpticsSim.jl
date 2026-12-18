"""Recompute the recipe decision, stress counts and timing medians from the CSVs."""
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

root = Path(sys.argv[1])


def groups(path, *keys):
    rows = defaultdict(list)
    with path.open() as stream:
        for row in csv.DictReader(stream):
            assert None not in row and all(row.values()), path
            for field, value in row.items():
                if field not in ("instrument", "branch", "quantity", "law", "eligible"):
                    assert value == "missing" or math.isfinite(float(value)), (path, row)
            rows[tuple(row[field] for field in keys)].append(row)
    assert rows, path
    return rows


def decision(name):
    scores = defaultdict(dict)
    accepted = set()
    for folder in ("", "refined", "edge", "low", "finalists"):
        base = root / folder / name
        if not Path(f"{base}-sweep.csv").exists():
            continue
        checks = groups(Path(f"{base}-mixtures.csv"), "modes")
        for (modes,), rows in groups(Path(f"{base}-sweep.csv"), "modes").items():
            assert len(rows) == 9 and len(checks[modes,]) == 3
            if not all(r["eligible"] == "true" for r in rows):
                continue
            if not all(float(r["coefficient_error"]) <= 0.05 and float(r["pupil_ratio"]) < 1
                       for r in checks[modes,]):
                continue
            k = int(modes)
            accepted.add(k)
            for row in rows:
                score = scores[row["law"], row["noise_fraction"]]
                score[0] = 1.0
                value = float(row["residual_rms"])
                assert math.isclose(score.get(k, value), value, rel_tol=1e-6)
                score[k] = value
    print(name, "linear and three-pattern pass", sorted(accepted))
    robust = set()
    if name == "spiders":
        for path in (root / "finalists").rglob("spiders-stress.csv"):
            for (k,), rows in groups(path, "modes").items():
                assert len(rows) == 256 and all(float(r["amplitude_nm"]) == 2.5 for r in rows)
                if all(float(r["error"]) <= 0.05 for r in rows):
                    robust.add(int(k))
    for case, score in scores.items():
        best = min(score, key=score.get)
        small = min(k for k, v in score.items() if v <= score[best] + 0.01)
        print(*case, "best", best, round(score[best], 5), "within 0.01", small)
        if robust and case[0] != "prototype":
            candidates = robust.intersection(score)
            best = min(candidates, key=score.get)
            small = min(k for k in candidates if score[k] <= score[best] + 0.01)
            print("also passing 256", *case, "best", best, "within 0.01", small)


for instrument in ("spiders", "cal2"):
    decision(instrument)

for path in sorted(root.rglob("*.csv")):
    if path.name.endswith("-screens.csv"):
        for (k, iteration), rows in groups(path, "modes", "iteration").items():
            if iteration != "1":
                continue
            fields = ["scc_ratio", "image_ratio", "flux_over_flat"]
            if rows[0]["pupil_nm"] != "missing":
                fields.append("pupil_nm")
            print(path.relative_to(root), k, len(rows),
                  *(round(median(float(r[f]) for r in rows), 5) for f in fields),
                  "improved", sum(float(r[fields[-1]]) < float(r["input_nm"]) for r in rows)
                  if fields[-1] == "pupil_nm" else sum(float(r["scc_ratio"]) < 1 for r in rows))
    elif path.name.endswith("-stress.csv"):
        for (k, amplitude), rows in groups(path, "modes", "amplitude_nm").items():
            errors = [float(r["error"]) for r in rows]
            print(path.relative_to(root), k, amplitude, len(rows), round(max(errors), 5),
                  "above 5%", sum(err > 0.05 for err in errors))
    elif path.name.endswith("-solvers.csv"):
        for (k, arm), rows in groups(path, "modes", "branch").items():
            assert len(rows) == 3
            print(path.relative_to(root), k, arm,
                  *(round(median(float(r[f]) for r in rows), 2)
                    for f in ("dense_us", "active_us", "sparse_us", "cgls_us")))
    elif path.name == "pixels.csv":
        for key, rows in groups(path, "instrument", "branch", "modes").items():
            print(path.name, *key, rows[0]["kept"], rows[0]["original"],
                  *(round(median(float(r[f]) for r in rows), 2)
                    for f in ("dense_us", "gather_and_dense_us", "packed_us")),
                  max(float(r["error"]) for r in rows))
    elif path.name in ("preparation.csv", "cal2-projection.csv"):
        field = "fit_ms" if path.name == "preparation.csv" else "best_pupil_nm"
        keys = ("instrument", "modes") if field == "fit_ms" else ("modes",)
        for key, rows in groups(path, *keys).items():
            print(path.relative_to(root), *key, round(median(float(r[field]) for r in rows), 4))
    else:
        groups(path)
