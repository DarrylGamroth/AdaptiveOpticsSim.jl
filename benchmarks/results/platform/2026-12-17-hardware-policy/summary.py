"""Summarize completed Pyramid graph steps, preserving order within each pair."""
import csv
from pathlib import Path
from statistics import median, quantiles
import sys

directory = Path(sys.argv[1])
for backend in ("cpu", "cu", "amd"):
    with (directory / f"{backend}.csv").open() as f:
        rows = list(csv.DictReader(f))
    by_case = {}
    for row in rows:
        assert row["backend"] == backend
        assert int(row["device_calls"]) == 0
        assert float(row["image_error"]) < 1e-4 and float(row["flux_error"]) < 2e-5
        if int(row["host_bytes"]):
            assert row["refresh"] == "true"
        key = row["side"], row["points"], row["mode"]
        by_case.setdefault(key, []).append(row)
    assert len(by_case) == (4 if backend == "cpu" else 8)
    for (side, points, mode), group in by_case.items():
        assert [int(r["pair"]) for r in group] == list(range(1, 7))
        blocks = [[int(t) * 1e-6 for t in r["ns"].split()] for r in group]
        assert all(len(b) == (2 if backend == "cpu" else 6) for b in blocks)
        times = sum(blocks, [])
        if mode == "ordinary":
            control = blocks
        row = group[0]
        p95 = quantiles(times, n=100, method="inclusive")[94]
        print(backend, side, points, mode, row["reason"], row["batch"], row["callbacks"],
              f'{float(row["prep_ms"]):.2f} {median(times):.4f} {p95:.4f} {max(times):.4f}',
              sum(int(r["host_bytes"]) for r in group), end=" ")
        if mode == "selected" and backend != "cpu":
            ratios = [median(b) / median(a) for a, b in zip(control, blocks, strict=True)]
            print(f"{100 * (median(ratios)-1):+.2f}% {sum(r < 1 for r in ratios)}/6")
        else:
            print()
