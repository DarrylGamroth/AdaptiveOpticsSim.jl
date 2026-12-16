"""Reduce status samples and frame times. KFD type 0 denotes a compute queue."""
import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median, quantiles

root = Path(sys.argv[1])
samples_by_label = defaultdict(list)
for path in root.glob("*.samples"):
    with path.open() as source:
        samples_by_label[path.stem].extend(csv.reader(source))
if not samples_by_label:
    with (root / "status.csv").open() as source:
        rows = csv.reader(source)
        next(rows)
        for label, *sample in rows:
            samples_by_label[label].append(sample)

out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(("worker", "condition", "compute_queues", "other_queues", "gtt_bytes",
              "vram_bytes", "clock_mhz", "frames", "median_ms", "p95_ms", "max_ms"))
for name in ("one", "capped", "trace"):
    cases = defaultdict(list)
    with (root / (name + ".csv")).open() as source:
        for row in csv.DictReader(source):
            assert int(row["device_bytes"]) == 0
            assert row["refresh"] == "true" or int(row["host_bytes"]) == 0
            if row["condition"] != "initial":
                values = [int(row[f"ns{i}"]) / 1e6 for i in range(1, 17)]
                cases[row["condition"]].extend(values)
    for label, times in cases.items():
        assert len(times) == 48
        samples = samples_by_label[label]
        queues = set()
        for sample in samples:
            processes = [entry.split(":") for entry in sample[-1].split(";")]
            queues.add(tuple(sum(int(p[k]) for p in processes) for k in (1, 2)))
        assert len(queues) == 1, (label, queues)
        gtt, vram = (median(int(row[k]) for row in samples) for k in (4, 5))
        clock = median(int(row[1]) for row in samples) / 1e6
        p95 = quantiles(times, n=100, method="inclusive")[94]
        out.writerow((name, label, *queues.pop(), int(gtt), int(vram), clock, len(times),
                      round(median(times), 3), round(p95, 3), round(max(times), 3)))
