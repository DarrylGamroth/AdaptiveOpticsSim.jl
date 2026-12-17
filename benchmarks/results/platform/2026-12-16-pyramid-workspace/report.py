"""Validate a fresh replay directory or summarize saved paired CSV files."""
import csv
from pathlib import Path
from statistics import median, quantiles
import sys

here = Path(__file__).resolve().parent
reference = here.parent / "2026-12-16-rocfft-mask" / "full" / "parity.csv"
methods = ("previous", "current")


def rows(path):
    with path.open() as f:
        return list(csv.reader(f))


def validate(run):
    expected = {(g, step, name): digest for g, step, name, *_, digest in rows(reference)[1:]
                if name != "batch_field"}
    checks = rows(run / "checks.csv")
    for first in methods:
        actual = {(label.rsplit("-", 1)[0], step, name): digest
                  for label, step, name, *_, digest in checks if label.endswith("-" + first)}
        assert actual == expected
    assert len(checks) == 2 * len(expected)
    print(len(expected), "matching digests per order")


def telemetry(samples, start, stop):
    window = [r for r in samples if start <= int(r[1]) <= stop]
    own, other = set(), set()
    for row in window:
        owners = {pid: int(n) for pid, n, _ in (s.split(":") for s in row[-1].split(";"))}
        own.add(owners.pop(row[0]))
        other.add(sum(owners.values()))
    assert len(own) == 1 and min(own) > 0
    return (min(own), max(other), median(int(r[3]) for r in window) / 1e6,
            median(int(r[4]) for r in window) / 1000, int(window[-1][8]) - int(window[0][8]))


def collect(run):
    validate(run)
    samples = rows(run / "status.csv")
    path = run / "paired.csv"
    with path.open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["graph", "prepared_first", "method", "block", "own_queues", "other_queues",
                         "clock_mhz", "temperature_c", "evicted_ms_delta", "host_bytes",
                         "device_calls", "device_bytes", "refresh", *[f"ns{i+1}" for i in range(8)]])
        for row in rows(run / "timing.csv"):
            label, method, block, start, stop, *values = row
            graph, first = label.rsplit("-", 1)
            stats = telemetry(samples, int(start), int(stop))
            writer.writerow([graph, first, method, block, *stats, *values])
    return path


def load(path):
    data = {}
    for row in rows(path)[1:]:
        graph, first, method, block, *_, host, calls, device, refresh = row[:-8]
        assert int(calls) == int(device) == 0 and (host == "0" or refresh == "true")
        group = data.setdefault((graph, first, method), [])
        assert int(block) == len(group) + 1
        group.append([int(t) / 1e6 for t in row[-8:]])
    assert len(data) == 8 and all(len(group) == 16 for group in data.values())
    return data


def summarize(runs, graph, orders):
    groups = [[block for run in runs for first in orders for block in run[graph, first, method]]
              for method in methods]
    for method, blocks in zip(methods, groups):
        times = [t for block in blocks for t in block]
        p95 = quantiles(times, n=100, method="inclusive")[94]
        print(graph, orders, method, "median/p95/max", median(times), p95, max(times))
    ratios = [100 * (median(b) / median(a) - 1) for a, b in zip(*groups)]
    print("median paired change %", median(ratios), "slower pairs", sum(x > 0 for x in ratios))


if __name__ == "__main__":
    paths = [Path(arg) for arg in sys.argv[1:]] or [here / "paired.csv", here / "repeat.csv"]
    runs = [load(collect(p) if p.is_dir() else p) for p in paths]
    for graph in ("gpi2", "revolt-copper"):
        for orders in (("previous",), ("current",), methods):
            summarize(runs, graph, orders)
