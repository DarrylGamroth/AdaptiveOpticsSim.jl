"""Check warmed instrument replay in Nsight Systems node-level SQLite exports."""

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import sqlite3
import sys


FRAMES = {
    "revolt-classic": 4,
    "revolt-copper": 4,
    "gpi2": 4,
    "gpi2-optical": 4,
    "cal2_llowfs": 4,
    "cal2_scc": 4,
    "cal2_scc_unfringed": 4,
    "spiders_matched": 4,
    "spiders_independent": 2,
}


EXPOSURES = {"endpoint": 2, "midpoint": 2}
# One submission per interval, a second readout after the first callback,
# and a separate post-callback clear for each of the two cameras.
EXPOSURE_LAUNCH_LIMIT = {"endpoint": 10 + 3, "midpoint": 5 + 3}


def check_trace(database, timings=None, *, exposures=False):
    # Assign asynchronous work to the range that submitted it, even if the
    # device finishes after the host leaves the NVTX range.
    ranges = database.execute("""
        SELECT coalesce(n.text, s.value), n.start, n.end
        FROM NVTX_EVENTS n LEFT JOIN StringIds s ON n.textId = s.id
        ORDER BY n.start
    """).fetchall()
    kernels = database.execute("""
        SELECT k.graphId, k.graphNodeId, k.correlationId, api.value, a.start, name.value,
               k.end - k.start
        FROM CUPTI_ACTIVITY_KIND_KERNEL k
        LEFT JOIN CUPTI_ACTIVITY_KIND_RUNTIME a USING (correlationId)
        LEFT JOIN StringIds api ON api.id = a.nameId
        LEFT JOIN StringIds name ON name.id = k.shortName
    """).fetchall()
    if not kernels:
        raise ValueError("No kernels recorded. Enable --cuda-graph-trace=node")
    submissions = database.execute("""
        SELECT r.correlationId, r.start
        FROM CUPTI_ACTIVITY_KIND_RUNTIME r JOIN StringIds s ON s.id = r.nameId
        WHERE s.value LIKE 'cuGraphLaunch%' OR s.value LIKE 'cudaGraphLaunch%'
    """).fetchall()
    for graph, node, correlation, api, _, name, _ in kernels:
        if not graph or not node or not (api or "").startswith(("cuGraphLaunch", "cudaGraphLaunch")):
            raise ValueError(f"{name} was not traced to a graph launch ({api}, {correlation=})")

    assigned = 0
    for label, start, end in ranges:
        if label not in (EXPOSURES if exposures else FRAMES):
            continue
        launches = [call for call, time in submissions if start <= time < end]
        # A clocked exposure spans multiple independently supplied pupils.
        # The single-submission gate still applies to ordinary frame traces.
        limit = EXPOSURE_LAUNCH_LIMIT[label] if exposures else 1
        if not 1 <= len(launches) <= limit:
            raise ValueError(f"Expected 1 to {limit} graph launches in {label} at {start}, got {len(launches)}")
        frame = [k for k in kernels if start <= k[4] < end]
        if not frame or any(k[2] not in launches for k in frame):
            raise ValueError(f"Incomplete graph coverage in {label} at {start}")
        if timings is not None:
            for *_, name, duration in frame:
                timings[label][name].append(duration)
        assigned += len(frame)
        yield label, len(launches), len(frame)
    if assigned != len(kernels):
        raise ValueError(f"Assigned {assigned} of {len(kernels)} kernels to replay ranges")


def write_timings(writer, frames, timings):
    writer.writerow(("profile", "frames", "kernel", "calls_per_frame",
                     "mean_total_us_per_frame", "pct_kernel_time"))
    for label, count in frames.items():
        durations = timings[label]
        total = sum(map(sum, durations.values()))
        for name, samples in sorted(durations.items(), key=lambda item: -sum(item[1])):
            elapsed = sum(samples)
            writer.writerow((label, count, name, len(samples) / count,
                             round(elapsed / count / 1000, 4), round(100 * elapsed / total, 4)))


def main(paths, *, timings=False, exposures=False):
    frames, launches, kernels = Counter(), Counter(), Counter()
    samples = defaultdict(lambda: defaultdict(list)) if timings else None
    for path in paths:
        with sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True) as db:
            for label, count, total in check_trace(db, samples, exposures=exposures):
                frames[label] += 1
                launches[label] += count
                kernels[label] += total
    # A profile may select individual plants. The capture gate always requires
    # the complete suite, including the separate noise-disabled optical replay.
    suite = EXPOSURES if exposures else FRAMES
    expected = {label: suite[label] for label in frames} if timings else suite
    if not frames or frames != expected:
        raise ValueError(f"Expected {expected}, observed {dict(frames)}")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if timings:
        return write_timings(writer, frames, samples)
    writer.writerow(("replay", "frames", "graph_launches_with_kernels", "captured_kernels"))
    for label in suite:
        writer.writerow((label, frames[label], launches[label], kernels[label]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timings", action="store_true",
                        help="report per-kernel timings for the supplied replay profiles")
    parser.add_argument("--exposures", action="store_true",
                        help="check the clocked exposures with several source samples per frame")
    parser.add_argument("paths", nargs="+")
    args = parser.parse_args()
    main(args.paths, timings=args.timings, exposures=args.exposures)
