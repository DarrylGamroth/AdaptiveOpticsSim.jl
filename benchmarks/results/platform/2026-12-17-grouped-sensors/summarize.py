"""Summarize synchronized samples, retaining allocation counts per block."""
import csv
import hashlib
from pathlib import Path
import statistics
import sys

import numpy as np

run = Path(sys.argv[1])
baseline = Path(sys.argv[2]) if len(sys.argv) > 2 else run
cases = ("classic", "copper", "gpi2", "spiders", "cal2-scc", "cal2-scc_unfringed", "cal2-llowfs")
targets = ("cpu", "cuda", "amdgpu")


def rows(path):
    with path.open() as f:
        return list(csv.reader(f))


def directory(case):
    # The CAL2 camera graphs use explicit flat and tilted inputs, no atmosphere.
    return baseline if case.startswith("cal2") else run


def timing(out):
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["case", "backend", "captured_nodes", "samples", "median_ms",
                     "p95_ms", "max_ms", "host_bytes_per_block", "device_calls",
                     "device_bytes", "refresh_blocks"])
    for case in cases:
        intervals = []
        for backend in targets:
            path = directory(case) / backend
            assert f"Verified {case}" in (path / "run.log").read_text().splitlines()
            data = rows(path / f"{case}.csv")
            blocks = [r for r in data if r[2] == "1"]
            assert len(blocks) == 4
            assert len(data) == 4 * (6 if case == "spiders" else 3 if case.startswith("cal2") else 16)
            intervals.extend((int(r[4]), int(r[5])) for r in blocks)
            ms = [int(r[6]) / 1e6 for r in data]
            host = " ".join(r[7] for r in blocks)
            device = [sum(int(r[i]) for r in blocks) for i in (8, 9)]
            refresh = " ".join(r[1] for r in blocks if r[10] == "true")
            p95 = statistics.quantiles(ms, n=100, method="inclusive")[94]
            writer.writerow([case, backend, data[0][3], len(data),
                             *(round(t, 6) for t in (statistics.median(ms), p95, max(ms))),
                             host, *device, refresh])
        intervals.sort()
        assert all(a[1] <= b[0] for a, b in zip(intervals, intervals[1:]))


def compare(root, case, backend, name, dtype):
    def read(target):
        data = (root / target / f"{case}-{name}.bin").read_bytes()
        return np.frombuffer(data, dtype).astype("f8")

    actual = read(backend)
    ref = read("cpu")
    assert actual.shape == ref.shape and np.isfinite(actual).all() and np.isfinite(ref).all()
    relative = np.linalg.norm(actual - ref) / np.linalg.norm(ref)
    flux = "" if name.endswith("pupil_opd") else abs(actual.sum() / ref.sum() - 1)
    return relative, flux


def parity(out):
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["case", "backend", "product", "relative_l2", "relative_flux", "prior_opd_l2"])
    for case in cases:
        root = directory(case)
        expected = rows(root / "cpu" / f"{case}.checks")
        assert len(expected) == {"classic": 9, "copper": 9, "gpi2": 15, "spiders": 24}.get(case, 2)
        for backend in targets:
            records = rows(root / backend / f"{case}.checks")
            for target, ref in zip(records, expected, strict=True):
                label, name, dtype, shape, total, digest = target
                assert target[:4] == ref[:4] and label == case
                raw = (root / backend / f"{case}-{name}.bin").read_bytes()
                assert hashlib.sha256(raw).hexdigest() == digest
                if backend == "cpu" or name.endswith("frame"):
                    continue  # CPU detector noise has its own stream
                if name.startswith(("pupils_", "mirrors_")):
                    assert digest == ref[-1]
                    continue
                assert dtype == "Float32"
                relative, flux = compare(root, case, backend, name, "f4")
                prior = ""
                if name.endswith("pupil_opd") and baseline != run:
                    prior, _ = compare(baseline, case, backend, name, "f4")
                writer.writerow([case, backend, name, relative, flux, prior])
                assert relative <= 1e-4, (case, backend, name, relative)
                assert flux == "" or flux <= 2e-5, (case, backend, name, flux)


with (run / "summary.csv").open("w") as f:
    timing(f)
with (run / "parity.csv").open("w") as f:
    parity(f)
