"""Summarize Nsight Systems node times for the optical resource experiment."""
import csv
import sqlite3
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path


def save(path, rows):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def coverage(intervals):
    end = total = 0
    for a, b in sorted(intervals):
        total += max(0, b - max(a, end))
        end = max(b, end)
    return total


def family(name):
    if name in ("regular_fft", "vector_fft"):
        return "fft"
    if "join" in name or "merge_scc" in name:
        return "join"
    if name in ("streaming_", "arithmetic_"):
        return "control"
    return "other"


def group_mask(mask):
    return tuple(int(word, 16) for word in mask.split(","))


def collect(filename):
    db = sqlite3.connect(Path(filename).resolve().as_uri() + "?mode=ro", uri=True)
    ranges = db.execute("""
        SELECT coalesce(n.text,s.value),n.start,n.end FROM NVTX_EVENTS n
        LEFT JOIN StringIds s ON n.textId=s.id WHERE n.end>n.start ORDER BY n.start
    """).fetchall()
    contexts = {cid: (sms, group_mask(mask)) for cid, sms, mask in db.execute("""
        SELECT contextId,numMultiprocessors,tpcMask FROM TARGET_INFO_CUDA_CONTEXT_INFO
        WHERE isGreenContext=1""")}
    assert len(ranges) == 3 * 5 * len(LEVELS)
    print("GPU, SM count, L2 bytes and peak memory bandwidth (B/s)",
          db.execute("SELECT name,smCount,l2CacheSize,memoryBandwidth FROM TARGET_INFO_GPU").fetchone())
    results = defaultdict(list)
    overlaps = []
    for label, start, end in ranges:
        workload, level = label.split("_", 1)
        if level.startswith("unfringed_"):
            workload, level = "scc_unfringed", level.removeprefix("unfringed_")
        target = int(level.split("_")[0])
        calls = [cid for cid, in db.execute("""
            SELECT a.correlationId FROM CUPTI_ACTIVITY_KIND_RUNTIME a
            JOIN StringIds s ON s.id=a.nameId WHERE a.start>=? AND a.start<?
            AND s.value LIKE 'cuGraphLaunch%'""", (start, end))]
        assert len(calls) == 8
        rows = db.execute("""
            SELECT k.start,k.end,k.greenContextId,k.correlationId,s.value,k.gridX,k.graphNodeId
            FROM CUPTI_ACTIVITY_KIND_KERNEL k JOIN StringIds s ON s.id=k.shortName
            WHERE k.end>? AND k.start<?""", (start, end)).fetchall()
        main = [r for r in rows if r[3] in calls]
        side = [r for r in rows if r[3] not in calls]
        counts = Counter(r[3] for r in main)
        per_job = {"llowfs": 67, "scc": 448, "scc_unfringed": 448}.get(workload, 1)
        assert len(counts) == 8 and set(counts.values()) == {per_job}
        assert all(start <= r[0] <= r[1] <= end and r[6] for r in main)
        ctx, = {r[2] for r in main}
        assert contexts[ctx][0] == target
        if "_" in level:
            interferer, = {r[2] for r in side}
            assert contexts[interferer][0] == 16
            assert all(a & b == 0 for a, b in zip(contexts[ctx][1], contexts[interferer][1]))
            wanted = "streaming_" if "memory" in level else "arithmetic_"
            assert {r[4] for r in side} == {wanted}
            a, b = min(r[0] for r in main), max(r[1] for r in main)
            fraction = coverage((max(a, x[0]), min(b, x[1])) for x in side) / (b - a)
            overlaps.append(fraction)
            assert fraction > 0.95, (label, fraction)
        else:
            assert not side
        durations = Counter()
        for t0, t1, _, _, name, grid, _ in main:
            group = family(name)
            durations[group] += t1 - t0
            if group in ("fft", "join"):
                durations[f"{name.rstrip('_')}_gridx{grid}"] += t1 - t0
        for group, dt in durations.items():
            results[(workload, group, level)].append(dt / 8000)
    print("Minimum stress coverage", min(overlaps))
    return results


def event_times(filename):
    lines = Path(filename).read_text().splitlines()
    assert any(line.startswith("Verified output equality") for line in lines)
    results = defaultdict(list)
    start = next(i for i, line in enumerate(lines) if line.startswith("start times"))
    for line in lines[start + 1:]:
        if line.startswith("event "):
            _, name, level, us = line.split()
            results[(name, "full", level)].append(float(us))
    assert len(results) == 5 * len(LEVELS)
    return results


def report(path, times, blocks):
    rows = []
    for workload, family_name in sorted({(w, f) for w, f, _ in times}):
        row = dict(workload=workload, family=family_name)
        for level in LEVELS:
            samples = times[workload, family_name, level]
            assert len(samples) == blocks
            row["us_" + level] = round(statistics.median(samples), 4)
        rows.append(row)
    save(path, rows)


LEVELS = ("68", "64", "60", "52", "36", "16", "52_memory", "52_compute")
kernels = collect(sys.argv[1])
report("kernels.csv", kernels, 3)
save("blocks.csv", [
    dict(workload=w, family=f, level=level, first_us=values[0],
         second_us=values[1], third_us=values[2])
    for (w, f, level), values in sorted(kernels.items())
    if f in ("fft", "join", "control")
])
report("events.csv", event_times(sys.argv[2]), 6)
