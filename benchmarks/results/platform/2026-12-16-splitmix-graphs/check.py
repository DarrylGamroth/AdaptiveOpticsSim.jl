"""Check exact same-device replay and summarize the paired blocks."""
import csv
from pathlib import Path
from statistics import median, quantiles
import sys

root = Path(sys.argv[1])
host_allocations = []


def rows(path):
    with path.open() as source:
        return list(csv.DictReader(source))


def refreshes(prefix, graph):
    stamps = {}
    for line in (root / f"{prefix}.log").read_text().splitlines():
        if line.startswith(f"refresh {graph} "):
            _, _, block, updated = line.split()
            stamps[int(block)] = updated == "true"
    assert len(stamps) == 6
    return stamps


def read_run(prefix, graph, size):
    data = rows(root / f"{prefix}-{graph}.csv")
    assert len(data) == 6
    nodes = int(data[0]["captured_nodes"])
    stamps = refreshes(prefix, graph) if isolated else None
    samples = []
    for block, row in enumerate(data, 1):
        assert int(row["block"]) == block
        assert int(row["captured_nodes"]) == nodes > 0
        host = int(row["host_bytes"])
        if stamps is not None:
            assert stamps[block] == bool(host), (prefix, graph, block, host)
        if host:
            host_allocations.append((prefix, graph, block, host))
        for key in ("device_bytes", "device_calls"):
            assert int(row[key]) == 0, (prefix, graph, block, key, row[key])
        values = [int(row[f"ns{i+1}"]) / 1e6 for i in range(size)]
        assert min(values) > 0
        samples.append(values)
    flat = sum(samples, [])
    p95 = quantiles(flat, n=100, method="inclusive")[94]
    print(prefix, graph, nodes, "nodes, ms median/p95/max",
          *(round(value, 4) for value in (median(flat), p95, max(flat))))
    return nodes, list(map(median, samples))


isolated = (root / "amdgpu-after-gpi2-refresh.csv").exists()
devices = ("amdgpu",) if isolated else ("cuda", "amdgpu")
for device in devices:
    before, after = (device + suffix for suffix in ("-before", "-after"))
    baseline = rows(root / f"{before}-checks.csv")
    changed = rows(root / f"{after}-checks.csv")
    assert len(baseline) == len(changed) == 42
    for a, b in zip(baseline, changed):
        assert a == b, (device, a, b)
    print(device, len(baseline), "identical products")
    for graph, size in (("gpi2", 32), ("spiders", 8)):
        n, a = read_run(before, graph, size)
        m, b = read_run(after, graph, size)
        assert m == n
        print("paired median changes (%)", [round((y / x - 1) * 100, 2)
              for x, y in zip(a, b)])

        if isolated:
            for prefix in (before, after):
                probes = rows(root / f"{prefix}-{graph}-refresh.csv")
                assert len(probes) == 8
                for row in probes:
                    assert int(row["device_calls"]) == int(row["device_bytes"]) == 0
                    if row["expired"] == "true":
                        assert row["refreshed"] == "true"
                    if row["refreshed"] == "false":
                        assert int(row["host_bytes"]) == 0
                print(prefix, graph, "probe bytes", [int(r["host_bytes"]) for r in probes])

if host_allocations:
    print("Nonzero host bytes by revision, graph and block", host_allocations)
    sys.exit("Strict zero-allocation check failed")
