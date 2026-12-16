"""Check repeated graph pairs and retain one copy of the shared product hashes."""
import csv
from pathlib import Path
from statistics import median, quantiles
import sys

here = Path(__file__).resolve().parent
previous = here.parents[1] / "2026-12-16-radeon-queues"
sys.path.insert(0, str(previous))
from worker import telemetry


def read(path):
    with path.open() as f:
        return list(csv.reader(f))


def check_products(runs):
    products = sorted(read(runs[0] / "checks.csv"))
    assert all(sorted(read(d / "checks.csv")) == products for d in runs[1:])
    digests = {(name, step, key): row[-1] for name, step, key, *row in products}
    assert len(digests) == len(products)
    for label in ("gpi2", "revolt-copper"):
        steps = {int(step) for graph, step, _ in digests if graph == label}
        assert steps == {1, 2, *range(34, 163, 8)}
        for k in (1, 162):
            assert (label, str(k), "batch_field") in digests
    for name, product, *row in read(previous / "parity.csv")[1:]:
        if name in ("copper", "gpi2"):
            step, key = product.split("_", 1)
            label = "revolt-copper" if name == "copper" else name
            assert digests[label, "98" if step == "last" else step, key] == row[-1]
    return products


def blocks(runs):
    for i, directory in enumerate(runs, 1):
        samples = read(directory / "status.csv")
        for row in read(directory / "timing.csv"):
            name, method, block, start, end, host, calls, device, refresh, *ns = row
            stats = telemetry(samples, int(start), int(end))
            assert len(ns) == 8 and calls == device == "0"
            assert host == "0" or refresh == "true"
            yield (i, name, method, int(block), *stats, host, calls, device, refresh,
                   *map(int, ns))


def report(data, n):
    for graph in ("gpi2", "revolt-copper"):
        results = []
        for method in ("control", "combined"):
            group = [r for r in data if r[1:3] == (graph, method)]
            assert [(r[0], r[3]) for r in group] == [
                (i, b) for i in range(1, n + 1) for b in range(1, 17)]
            times = [t / 1e6 for r in group for t in r[-8:]]
            p95 = quantiles(times, n=100, method="inclusive")[94]
            print(graph, method, "median/p95/max ms", median(times), p95, max(times))
            results.append((median(times), [median(r[-8:]) for r in group]))
        (base, left), (candidate, right) = results
        print("reduction %", 100 * (1 - candidate / base),
              "paired wins", sum(x > y for x, y in zip(left, right)), "/", len(left))


out, *runs = map(Path, sys.argv[1:])
checks = check_products(runs)
data = list(blocks(runs))
report(data, len(runs))
with (out / "blocks.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(("pass", "graph", "method", "block", "queues", "samples",
                     "clock_mhz", "temperature_c", "peak_gtt_bytes", "peak_vram_bytes",
                     "evicted_ms_delta", "host_bytes", "device_calls", "device_bytes",
                     "refresh", *(f"ns{i}" for i in range(1, 9))))
    writer.writerows(data)
with (out / "parity.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(("graph", "step", "name", "type", "shape", "sum_abs", "sha256"))
    writer.writerows(checks)
