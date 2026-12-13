"""Check warmed instrument replay in Nsight Systems node-level SQLite exports."""

from collections import Counter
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


def check_trace(database):
    # Assign asynchronous work to the range that submitted it, even if the
    # device finishes after the host leaves the NVTX range.
    ranges = database.execute("""
        SELECT coalesce(n.text, s.value), n.start, n.end
        FROM NVTX_EVENTS n LEFT JOIN StringIds s ON n.textId = s.id
        ORDER BY n.start
    """).fetchall()
    kernels = database.execute("""
        SELECT k.graphId, k.graphNodeId, k.correlationId, api.value, a.start, name.value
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
    for graph, node, correlation, api, _, name in kernels:
        if not graph or not node or not (api or "").startswith(("cuGraphLaunch", "cudaGraphLaunch")):
            raise ValueError(f"{name} was not traced to a graph launch ({api}, {correlation=})")

    assigned = 0
    for label, start, end in ranges:
        if label not in FRAMES:
            continue
        launches = [call for call, time in submissions if start <= time < end]
        if len(launches) != 1:
            raise ValueError(f"Expected one graph launch in {label} at {start}, got {len(launches)}")
        frame = [k for k in kernels if start <= k[4] < end]
        if not frame or any(k[2] != launches[0] for k in frame):
            raise ValueError(f"Incomplete graph coverage in {label} at {start}")
        assigned += len(frame)
        yield label, len(launches), len(frame)
    if assigned != len(kernels):
        raise ValueError(f"Assigned {assigned} of {len(kernels)} kernels to replay ranges")


def main(paths):
    frames, launches, kernels = Counter(), Counter(), Counter()
    for path in paths:
        with sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True) as db:
            for label, count, total in check_trace(db):
                frames[label] += 1
                launches[label] += count
                kernels[label] += total
    if frames != FRAMES:
        raise ValueError(f"Expected {FRAMES}, observed {dict(frames)}")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("replay", "frames", "graph_launches_with_kernels", "captured_kernels"))
    for label in FRAMES:
        writer.writerow((label, frames[label], launches[label], kernels[label]))


if __name__ == "__main__":
    main(sys.argv[1:])
