"""Summarize marked ROCprofiler or CUPTI kernel intervals on one device."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median


def hip_ranges(directory):
    markers, = directory.rglob("*marker_api_trace.csv")
    kernels, = directory.rglob("*kernel_trace.csv")
    with markers.open() as f:
        ranges = [(row["Function"], int(row["Start_Timestamp"]), int(row["End_Timestamp"]))
                  for row in csv.DictReader(f) if row["Domain"] == "MARKER_CORE_RANGE_API"]
    selected = defaultdict(list)
    devices = set()
    with kernels.open() as f:
        for row in csv.DictReader(f):
            start, stop = int(row["Start_Timestamp"]), int(row["End_Timestamp"])
            for label, lo, hi in ranges:
                if start < lo < stop:
                    raise ValueError(f"unretired kernel at start of {label}")
                if lo <= start < hi:
                    devices.add(row["Agent_Id"])
                    if stop > hi:
                        raise ValueError(f"unretired kernel at end of {label}")
                    selected[label].append((start, stop, int(row["Stream_Id"]),
                                            row["Kernel_Name"], int(row["Queue_Id"])))
    if len(devices) != 1:
        raise ValueError(f"expected one HIP device in {directory}")
    for label, _, _ in ranges:
        yield label, selected[label]


def cuda_ranges(directory):
    for path in sorted(directory.glob("*.json")):
        with path.open() as f:
            rows = json.load(f)["device"]
        if len({row["device"] for row in rows if row.get("grid") is not None}) != 1:
            raise ValueError(f"expected one CUDA device in {path}")
        kernels = []
        for row in rows:
            if row.get("grid") is None:
                continue
            start = round(row["start_ns"])
            kernels.append((start, start + round(row["duration_ns"]), row["stream"],
                            row["name"], None))
        yield path.stem, kernels


def compact(name):
    return " ".join(name.partition("(CompilerMetadata")[0].split())[:96].rstrip()


def union_ns(intervals):
    total = end = 0
    for start, stop in sorted(intervals):
        total += max(0, stop - max(start, end))
        end = max(end, stop)
    return total


def summarize(label, kernels):
    if not kernels:
        raise ValueError(f"no kernel records in {label}")
    # Time with two or more active streams is a union. Never count a triple
    # intersection three times. Also retain the distinct intersecting pairs.
    longest = 0
    concurrent = []
    active = []
    streams = defaultdict(Counter)
    durations = Counter()
    samples = defaultdict(list)
    pairs = Counter()
    intersections = Counter()
    for start, stop, stream, name, queue in sorted(kernels):
        if start < 0 or stop <= start:
            raise ValueError(f"invalid kernel interval {start}..{stop}")
        active = [a for a in active if a[0] > start]
        key = compact(name)
        streams[stream][key] += 1
        durations[stream] += stop - start
        samples[stream, key].append(stop - start)
        for end, other, previous in active:
            if stream == other:
                continue
            delta = min(stop, end) - start
            concurrent.append((start, start + delta))
            pair = (other, previous, stream, key)
            pairs[pair] += 1
            intersections[pair] += delta
            longest = max(longest, delta)
        active.append((stop, stream, key))
    busy = union_ns((row[0], row[1]) for row in kernels)
    overlap = union_ns(concurrent)
    queues = {row[4] for row in kernels} - {None}
    total = (label, len(kernels), len(streams), len(queues) or "", sum(durations.values()),
             busy, overlap, sum(pairs.values()), longest)
    by_stream = [(label, s, sum(c.values()), durations[s],
                  " | ".join(k for k, _ in c.most_common(4))) for s, c in sorted(streams.items())]
    by_pair = [(label, *pair, count, intersections[pair]) for pair, count in pairs.most_common()]
    by_kernel = [(label, *key, len(ns), min(ns), median(ns), max(ns))
                 for key, ns in sorted(samples.items())]
    return total, by_stream, by_pair, by_kernel


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", choices=("amdgpu", "cuda"))
    parser.add_argument("output", type=Path)
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    reader = cuda_ranges if args.backend == "cuda" else hip_ranges
    totals, streams, pairs, durations = [], [], [], []
    for directory in args.inputs:
        for label, kernels in reader(directory):
            if any(r[0] == label for r in totals):
                raise ValueError(f"repeated range {label}")
            total, by_stream, by_pair, by_kernel = summarize(label, kernels)
            totals.append(total)
            streams.extend(by_stream)
            pairs.extend(by_pair)
            durations.extend(by_kernel)
    if not totals:
        raise ValueError("no activity ranges")
    args.output.mkdir(exist_ok=True, parents=True)
    for name, rows, fields in (
        ("activity", totals, "case kernels streams hip_queues kernel_ns busy_ns overlap_ns pairs longest_ns"),
        ("streams", streams, "case stream kernels kernel_ns frequent_kernels"),
        ("pairs", pairs, "case first_stream first_kernel second_stream second_kernel pairs summed_ns"),
        ("durations", durations, "case stream kernel count min_ns median_ns max_ns"),
    ):
        with (args.output / f"{name}.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)


if __name__ == "__main__":
    main()
