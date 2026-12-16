"""Verify paired replay outputs and summarize wall times and block telemetry."""
import csv
import sys
from pathlib import Path
from statistics import median, quantiles

root, output = map(Path, sys.argv[1:])
labels = ("classic", "copper", "gpi2", "spiders", "cal2-scc", "cal2-scc_unfringed",
          "cal2-llowfs")


def load(path):
    with path.open() as f:
        return list(csv.reader(f))


def telemetry(samples, start, end):
    active = [row for row in samples if start <= int(row[1]) <= end]
    assert active, (start, end)
    queues = set()
    for row in active:
        pid, *_ = row
        owners = [q.split(":") for q in row[-1].split(";")]
        assert len(owners) == 1 and owners[0][0] == pid, owners
        queues.add(int(owners[0][1]))
    assert len(queues) == 1 and min(queues) > 0, queues
    return (queues.pop(), len(active), median(int(x[3]) for x in active) / 1e6,
            median(int(x[4]) for x in active) / 1000,
            max(int(x[6]) for x in active), max(int(x[7]) for x in active),
            int(active[-1][8]) - int(active[0][8]))


def summarize(mode, label, samples, blocks):
    raw = load(root / mode / (label + ".csv"))
    size = {"spiders": 6, "classic": 16, "gpi2": 16, "copper": 16}.get(label, 3)
    assert len(raw) == 4 * size
    assert len({row[3] for row in raw}) == 1
    counts, clocks, times = set(), [], []
    host_total = refreshes = 0
    for i in range(4):
        group = raw[i * size:(i + 1) * size]
        assert all(row[0] == label and int(row[1]) == i+1 for row in group)
        assert [int(row[2]) for row in group] == list(range(1, size + 1))
        assert len({tuple(row[3:6] + row[7:]) for row in group}) == 1
        _, _, _, nodes, start, stop, _, host, calls, device, refresh = group[0]
        assert int(nodes) > 0 and int(calls) == int(device) == 0
        assert host == "0" or refresh == "true", (mode, label, host)
        host_total += int(host)
        refreshes += refresh == "true"
        stats = telemetry(samples, int(start), int(stop))
        counts.add(stats[0])
        clocks.append(stats[2])
        ns = [int(row[6]) for row in group]
        times.extend(t / 1e6 for t in ns)
        blocks.writerow((mode, label, i + 1, nodes, *stats, host, calls, device,
                         refresh, *ns, *([""] * (16 - size))))
    assert len(counts) == 1
    return (mode, label, nodes, counts.pop(), median(clocks), len(times),
            round(median(times), 4), round(quantiles(times, n=100, method="inclusive")[94], 4),
            round(max(times), 4), host_total, refreshes)


with (output / "blocks.csv").open("w") as f, (output / "summary.csv").open("w") as g:
    blocks = csv.writer(f, lineterminator="\n")
    summary = csv.writer(g, lineterminator="\n")
    blocks.writerow(("mode", "graph", "block", "captured_nodes", "queues", "samples",
                     "clock_mhz", "temperature_c", "peak_gtt_bytes", "peak_vram_bytes",
                     "evicted_ms_delta", "host_bytes", "device_calls", "device_bytes", "refresh",
                     *(f"ns{i}" for i in range(1, 17))))
    summary.writerow(("mode", "graph", "captured_nodes", "queues", "clock_mhz", "steps",
                      "median_ms", "p95_ms", "max_ms", "total_host_bytes", "refreshes"))
    for mode in ("default", "capped"):
        status = load(root / mode / "status.csv")
        for label in labels:
            summary.writerow(summarize(mode, label, status, blocks))

with (output / "parity.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(("graph", "product", "type", "shape", "sum_abs", "sha256"))
    for label in labels:
        left, right = (load(root / m / (label + ".checks")) for m in ("default", "capped"))
        assert left and left == right, label
        assert all(len(row) == 6 and row[0] == label for row in left)
        assert len({row[1] for row in left}) == len(left)
        writer.writerows(left)

# Retain the samples around the longest SPIDERS exposure in each pass.
with (output / "longest.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(("mode", "block", "longest_exposure", "ms_from_block_start", "busy_percent",
                     "clock_mhz", "gtt_bytes", "vram_bytes", "evicted_ms", "queues"))
    for mode in ("default", "capped"):
        raw = load(root / mode / "spiders.csv")
        longest = max(raw, key=lambda row: int(row[6]))
        start, end = map(int, longest[4:6])
        for row in load(root / mode / "status.csv"):
            if start <= int(row[1]) <= end:
                writer.writerow((mode, *longest[1:3], (int(row[1]) - start) / 1e6, row[2],
                                 int(row[3]) / 1e6, *row[6:9], row[-1].split(":")[1]))
